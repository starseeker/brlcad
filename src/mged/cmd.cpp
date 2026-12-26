/*                        C M D . C P P
 * BRL-CAD
 *
 * Copyright (c) 1985-2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This program is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public License
 * version 2.1 as published by the Free Software Foundation.
 *
 * This program is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with this file; see the file named COPYING for more
 * information.
 */
/** @file mged/cmd.cpp
 *
 * The hooks to most of mged's commands when running in console mode.
 *
 */

#include "common.h"

#include "ged/display_obol_private.h"

/* Includes for C++17 threading support (used for async ged_exec) */
#include <atomic>
#include <condition_variable>
#include <functional>
#include <mutex>
#include <thread>

#include "./mged.h"

#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <string.h>
#ifdef HAVE_SYS_TIME_H
#  include <sys/time.h>
#endif
#ifdef HAVE_SYS_TYPES_H
#  include <sys/types.h>
#endif
#include "bio.h"
#include "bresource.h"
#include "libtermio.h"


#include "vmath.h"
#include "bu/getopt.h"
#include "bu/interrupt.h"
#include "bu/path.h"
#include "bu/datetime.h"
#include "bu/snooze.h"
#include "bn.h"
#include "ged/draw.h"
#include "ged/view.h"
#include "rt/edit.h"
#include "rt/geom.h"
#include "ged.h"

/* Headless (offscreen software) display endpoint, so `screengrab` can capture
 * the scene when mged runs without a GUI (e.g. mged -c for automated testing).
 * Mirrors gsh's headless endpoint setup. */
#include "BObol/BDisplayEndpoint.h"
#include "BObol/BHostFactory.h"
#include "BObol/BHeadlessWindowHost.h"

#include "tcl.h"
#ifdef HAVE_TK
#  include "tk.h"
#endif

#include "tclcad.h"

#include "./cmd.h"
#include "./mged_display.h"
#include "./sedit.h"

extern "C" void mged_finish(struct mged_state *s, int exitcode); /* in mged.c */
extern "C" void update_grids(struct mged_state *s, fastf_t sf);		/* in grid.c */
extern "C" void set_localunit_TclVar(struct mged_state *s);		/* in chgmodel.c */
extern "C" void init_qray(void);			/* in qray.c */

/* in tclsync.c */
extern "C" Tcl_Obj *BuildInterpSnapshot(Tcl_Interp *interp);
extern "C" int ReplayInterpSnapshot(Tcl_Interp *interp, Tcl_Obj *snapshot);


extern "C" {
// FIXME: Globals
struct cmd_list head_cmd_list;
struct cmd_list *curr_cmd_list;
static int glob_compat_mode = 1;
static int output_as_return = 1;
Tk_Window tkwin = NULL;

/* GUI output hooks use these variables to track the Tcl command which receives
 * output and whether MGED's process-global bu_log hook is installed. */
static struct bu_vls tcl_output_cmd = BU_VLS_INIT_ZERO;
static int gui_output_hook_active = 0;

/* Thread-safe buffer: bu_log output from any thread is accumulated here under
 * MGED_SEM_LOG protection.  The main thread drains it to the Tcl interp via
 * mged_pr_output(), which is called from refresh() and the log_drain timer. */
static struct bu_vls tcl_log_str = BU_VLS_INIT_ZERO;

/* Dedicated semaphore for the log buffer.
 * Using a named application semaphore instead of BU_SEM_SYSCALL avoids
 * holding a global library semaphore while doing unrelated work, and prevents
 * deadlocks that would occur if Tcl callbacks triggered by mged_pr_output
 * themselves called bu_log (which also acquires BU_SEM_SYSCALL). */
static int MGED_SEM_LOG = -1;
}

/* Wake event the worker posts to break the main thread out of Tcl_DoOneEvent.
 * It carries no payload pointing into the run_ged_async frame,
 * so it is safe to service even if a later Tcl_DoOneEvent runs it after the
 * loop has already exited via 'done'.  The anonymous namespace also avoids
 * potential future name collisions. */
namespace {

struct WakeEvent {
    Tcl_Event event;
};

/* Commands with owned worker or subprocess state must translate SIGINT into
 * cooperative cancellation rather than longjmp past their cleanup. */
static volatile sig_atomic_t command_signal_interrupt = 0;

enum class command_interrupt_mode {
    legacy,
    cooperative
};

static void
command_interrupt(int UNUSED(signal_number))
{
    command_signal_interrupt = 1;
}

struct AsyncCommandState {
    std::atomic<bool> interrupt_requested{false};
    Tcl_Interp *search_interp = nullptr;
};

static AsyncCommandState *
active_command_state(struct mged_state *s)
{
    return s ? static_cast<AsyncCommandState *>(s->command_state) : nullptr;
}


static void
delete_search_interp(AsyncCommandState *command_state)
{
    if (!command_state || !command_state->search_interp)
	return;

    Tcl_DeleteInterp(command_state->search_interp);
    command_state->search_interp = nullptr;
}

struct GuiThreadRequest {
    mged_gui_callback_t callback = nullptr;
    void *data = nullptr;
    std::mutex mutex;
    std::condition_variable completed;
    bool done = false;
};

struct GuiThreadEvent {
    Tcl_Event event;
    GuiThreadRequest *request;
};

}

/* Worker events queued for the GUI thread and not yet run.  On Aqua, Tk's
 * event setup proc pumps the Cocoa run loop and can eat Tcl_ThreadAlert, so
 * gui_events_setup_proc keeps Tcl from blocking while any are pending. */
static std::atomic<int> gui_events_pending{0};

static void
gui_events_setup_proc(ClientData UNUSED(client_data), int UNUSED(flags))
{
    if (gui_events_pending.load(std::memory_order_acquire) <= 0)
	return;

    Tcl_Time no_block = {0, 0};
    Tcl_SetMaxBlockTime(&no_block);
}

static void
queue_gui_event(Tcl_ThreadId thread, Tcl_Event *event)
{
    gui_events_pending.fetch_add(1, std::memory_order_release);
    Tcl_ThreadQueueEvent(thread, event, TCL_QUEUE_TAIL);
    Tcl_ThreadAlert(thread);
}

extern "C" void
mged_gui_events_init(void)
{
    /* Tcl runs the newest source first, so registering before Tk puts this
     * setup proc after Tk's.  mged_setup can run more than once. */
    static bool registered = false;
    if (registered)
	return;

    Tcl_CreateEventSource(gui_events_setup_proc, NULL, NULL);
    registered = true;
}

/* No-op wake proc */
static int
wake_proc(Tcl_Event* UNUSED(evPtr), int UNUSED(mask))
{
    gui_events_pending.fetch_sub(1, std::memory_order_release);
    /* MUST return 1 so Tcl_ServiceEvent frees the event (ckfree);
     * returning 0 would restore the proc and requeue it forever.  Do NOT free the
     * event here -- Tcl owns it. */
    return 1;
}

/* Execute a display-affine callback queued by a GED worker.  Tcl services
 * this event on the thread that owns the GUI and its graphics contexts. */
static int
gui_thread_proc(Tcl_Event *event_ptr, int UNUSED(mask))
{
    GuiThreadEvent *event = reinterpret_cast<GuiThreadEvent *>(event_ptr);
    GuiThreadRequest *request = event->request;

    gui_events_pending.fetch_sub(1, std::memory_order_release);
    request->callback(request->data);

    /* Keep the request lock through notification.  The waiting worker cannot
     * destroy its stack-based request until this event has stopped using it. */
    std::lock_guard<std::mutex> lock(request->mutex);
    request->done = true;
    request->completed.notify_one();
    return 1;
}

extern "C" void
mged_run_on_gui_thread(struct mged_state *s, mged_gui_callback_t callback,
	void *data)
{
    if (!s || !callback)
	return;

    if (s->startup.ui != MGED_UI_GUI || !s->gui_thread_id ||
	Tcl_GetCurrentThread() == s->gui_thread_id) {
	callback(data);
	return;
    }

    GuiThreadRequest request;
    request.callback = callback;
    request.data = data;

    GuiThreadEvent *event = reinterpret_cast<GuiThreadEvent *>(
	ckalloc(sizeof(GuiThreadEvent)));
    event->event.proc = gui_thread_proc;
    event->request = &request;

    /* The worker is synchronously blocked on this request.  Put it ahead of
     * self-renewing Tk render and progressive-timer events; queueing at the
     * tail can starve command completion while those events keep producing
     * more work. */
    gui_events_pending.fetch_add(1, std::memory_order_release);
    Tcl_ThreadQueueEvent(s->gui_thread_id, reinterpret_cast<Tcl_Event *>(event),
	TCL_QUEUE_HEAD);
    Tcl_ThreadAlert(s->gui_thread_id);

    std::unique_lock<std::mutex> lock(request.mutex);
    request.completed.wait(lock, [&request]() { return request.done; });
}

/* Query on the Tcl owner thread before dispatching work.  Text windows can
 * have different widths and fonts, so use the active command window. */
static void
mged_terminal_columns(struct mged_state *s)
{
    int columns = 0;
    if (!s->gedp) return;
    if (s->startup.ui == MGED_UI_CLASSIC) {
	if (termio_get_winsize(fileno(stdout), NULL, &columns) != 0) columns = 0;
    }
#ifdef HAVE_TK
    else if (s->startup.ui == MGED_UI_GUI && curr_cmd_list && tkwin) {
	struct bu_vls key = BU_VLS_INIT_ZERO;
	bu_vls_sprintf(&key, "%s,cmd_text", bu_vls_cstr(&curr_cmd_list->cl_name));
	Tcl_InterpState saved = Tcl_SaveInterpState(s->interp, TCL_OK);
	const char *path = Tcl_GetVar2(s->interp, "mged_gui", bu_vls_cstr(&key), TCL_GLOBAL_ONLY);
	Tk_Window text = path ? Tk_NameToWindow(s->interp, path, tkwin) : NULL;
	if (text) {
	    Tcl_Obj *args[3] = {Tcl_NewStringObj(path, -1),
		Tcl_NewStringObj("cget", -1), Tcl_NewStringObj("-font", -1)};
	    for (auto *arg : args) Tcl_IncrRefCount(arg);
	    if (Tcl_EvalObjv(s->interp, 3, args, TCL_EVAL_GLOBAL) == TCL_OK) {
		Tk_Font font = Tk_GetFont(s->interp, text, Tcl_GetStringResult(s->interp));
		if (font) {
		    const int cell = Tk_TextWidth(font, "M", 1);
		    /* Text widgets reserve a border and insertion padding. */
		    const int text_inset = 8;
		    if (cell > 0) columns = (Tk_Width(text) - text_inset) / cell;
		    Tk_FreeFont(font);
		}
	    }
	    for (auto *arg : args) Tcl_DecrRefCount(arg);
	}
	Tcl_RestoreInterpState(s->interp, saved);
	bu_vls_free(&key);
    }
#endif
    ged_set_terminal_columns(s->gedp, columns > 0 ? (size_t)columns : 0);
}


struct MgedGedOwnerRequest {
    ged_exec_owner_task_t task;
    void *task_data;
    int result;
};

static void
mged_ged_owner_task(void *data)
{
    MgedGedOwnerRequest *request = static_cast<MgedGedOwnerRequest *>(data);
    request->result = request->task(request->task_data);
}

extern "C" int
mged_ged_owner_dispatch(void *client_data, ged_exec_owner_task_t task,
	void *task_data)
{
    struct mged_state *s = static_cast<struct mged_state *>(client_data);
    if (!s || !task)
	return 0;
    MgedGedOwnerRequest request = {task, task_data, 0};
    mged_run_on_gui_thread(s, mged_ged_owner_task, &request);
    return request.result;
}

/* Internal C++ async helper.
 *
 * In GUI (non-classic, interactive) mode: runs 'func' in a std::thread while
 * the main thread pumps the Tcl event loop so that Tk GUI events stay
 * responsive and the log-drain timer can flush intermediate bu_log output.
 * s->cmd_running is set to 1 for the duration so the central command
 * dispatcher can reject re-entrant access to shared GED state.
 *
 * In classic / non-interactive mode: runs 'func' synchronously on the calling
 * thread without pumping the event loop, so that scripted stdin commands
 * execute in order without interference from channel handlers.
 *
 * In both cases the caller's stack frame remains valid for the entire call.
 * Commands which service their own events can disable worker dispatch to
 * retain toolkit thread ownership while using the same command-state guard.
 * Cooperative mode translates terminal SIGINT into that command state rather
 * than allowing MGED's legacy signal handlers to bypass command cleanup.
 */
static int
run_ged_async(struct mged_state *s, std::function<int()> func,
	command_interrupt_mode interrupt_mode = command_interrupt_mode::legacy,
	bool use_worker = true)
{
    /* In classic / non-interactive mode there is no GUI to keep responsive,
     * and stdin may be a script file.  Pumping the Tcl event loop while a
     * command runs would cause stdin_input to fire for the next scripted line
     * while cmd_running==1, dropping it with "command already running".
     * Run synchronously instead so all scripted commands execute in order. */
    if (s->cmd_running) {
	bu_log("mged: refusing re-entrant GED command execution\n");
	return BRLCAD_ERROR;
    }

    mged_terminal_columns(s);

    AsyncCommandState command_state;

    s->command_state = &command_state;
    s->cmd_running = 1;

    if (!use_worker || s->startup.ui != MGED_UI_GUI) {
	void (*previous_sigint)(int) = SIG_DFL;
	if (interrupt_mode == command_interrupt_mode::cooperative) {
	    command_signal_interrupt = 0;
	    previous_sigint = signal(SIGINT, command_interrupt);
	    if (previous_sigint == SIG_ERR) {
		bu_log("Unable to install the command interrupt handler.\n");
		s->command_state = NULL;
		s->cmd_running = 0;
		return BRLCAD_ERROR;
	    }
	}
	int command_result = func();
	bool interrupted = command_state.interrupt_requested.load(std::memory_order_acquire) ||
	    (interrupt_mode == command_interrupt_mode::cooperative &&
	    command_signal_interrupt);
	if (interrupt_mode == command_interrupt_mode::cooperative &&
		signal(SIGINT, previous_sigint) == SIG_ERR) {
	    bu_log("Unable to restore the command interrupt handler.\n");
	    command_result = BRLCAD_ERROR;
	}
	if (interrupt_mode == command_interrupt_mode::cooperative)
	    command_signal_interrupt = 0;
	delete_search_interp(&command_state);
	s->command_state = NULL;
	s->cmd_running = 0;
	if (interrupted) {
	    bu_vls_strcpy(s->gedp->ged_result_str, "Command interrupted.");
	    return BRLCAD_ERROR;
	}
	return command_result;
    }

    Tcl_Obj *saved_result = Tcl_GetObjResult(s->interp);
    Tcl_IncrRefCount(saved_result);
    Tcl_ResetResult(s->interp);
    struct ged_view_context *foreground_view = ged_view_active_ctx(s->gedp);
    bobol_display_endpoint_t *foreground_endpoint = foreground_view ?
	ged_view_context_obol_endpoint_get(foreground_view) : NULL;
    const int foreground_deferred = foreground_endpoint ?
	bobol_display_endpoint_foreground_activity_begin(
	    foreground_endpoint) : 0;
    Tcl_ThreadId main_tid = Tcl_GetCurrentThread();
    std::atomic<bool> done{false};
    std::atomic<int> result{0};

    /* must suppress SIGINT for the duration of the worker pump. Otherwise,
     * SIGINT would longjmp to the outer frame, skipping worker.join(). SIG_IGN
     * is just for this window and is restored after .join().  GUI Control-C
     * uses the cooperative command-state flag instead of a signal longjmp.
     */
    void (*prev_sigint)(int) = signal(SIGINT, SIG_IGN);

    std::thread worker([&]() {
	int command_result = func();
	if (command_state.search_interp)
	    bu_log("search interp: cleaning up after an incomplete search\n");
	delete_search_interp(&command_state);
	result.store(command_result, std::memory_order_release);
	done.store(true, std::memory_order_release);
	/* MUST allocate with ckalloc (NOT bu_malloc): Tcl_ServiceEvent
	 * frees this block via ckfree after wake_proc returns 1 */
	WakeEvent *ev = (WakeEvent *)ckalloc(sizeof(WakeEvent));
	ev->event.proc = wake_proc;
	queue_gui_event(main_tid, (Tcl_Event *)ev);
    });

    /* Block until woken. The worker's queued wake event is the primary wakeup
     * (Tcl services the event queue before it ever blocks, so there is no
     * lost-wakeup race); log_drain_callback timer is the liveness backstop and
     * continues to stream intermediate bu_log output to the command prompt */
    /* A worker may be waiting for a GUI-thread callback.  A staged shutdown
     * must therefore keep servicing events until the worker has completed. */
    while (!done.load(std::memory_order_acquire)) {
	Tcl_DoOneEvent(TCL_ALL_EVENTS);
	mged_pr_output(s->interp);
    }

    worker.join();

    struct ged_view_context *current_view = ged_view_active_ctx(s->gedp);
    if (foreground_deferred && current_view &&
	ged_view_context_obol_endpoint_get(current_view) == foreground_endpoint)
	(void)bobol_display_endpoint_foreground_activity_end(
	    foreground_endpoint);

    /* Restore the caller's SIGINT */
    (void)signal(SIGINT, prev_sigint);

    /* Join establishes that neither the command nor any worker-side cleanup
     * can append more output before the final drain. */
    mged_pr_output(s->interp);
    Tcl_SetObjResult(s->interp, saved_result);
    Tcl_DecrRefCount(saved_result);
    bool interrupted = command_state.interrupt_requested.load(std::memory_order_acquire);
    s->command_state = NULL;
    s->cmd_running = 0;

    if (interrupted) {
	bu_vls_strcpy(s->gedp->ged_result_str, "Command interrupted.");
	return BRLCAD_ERROR;
    }

    return result.load(std::memory_order_acquire);
}

extern "C" {

int
mged_request_command_interrupt(struct mged_state *s)
{
    if (!s || !s->cmd_running || !s->command_state)
	return 0;

    AsyncCommandState *command_state = active_command_state(s);
    command_state->interrupt_requested.store(true, std::memory_order_release);
    (void)ged_exec_cancel_request(s->gedp);
    return 1;
}


int
mged_command_interrupted(struct mged_state *s)
{
    if (!s || !s->command_state)
	return 0;

    AsyncCommandState *command_state = active_command_state(s);
    return (command_signal_interrupt ||
	command_state->interrupt_requested.load(std::memory_order_acquire) ||
	ged_exec_cancel_requested(s->gedp)) ? 1 : 0;
}


int
cmd_interrupt(ClientData clientData, Tcl_Interp *interpreter, int argc, const char *argv[])
{
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);

    if (argc != 1) {
	Tcl_AppendResult(interpreter, "Usage: ", argv[0], NULL);
	return TCL_ERROR;
    }
    Tcl_SetObjResult(interpreter, Tcl_NewBooleanObj(mged_request_command_interrupt(ctp->s)));
    return TCL_OK;
}


/**
 * Initialise the dedicated MGED log-buffer semaphore.
 *
 * Must be called once, early in mged_setup(), before any parallel code runs.
 */
void
mged_sem_log_init(void)
{
    if (MGED_SEM_LOG < 0)
	MGED_SEM_LOG = bu_semaphore_register("MGED_SEM_LOG");
}

/* Tcl timer callback: drain accumulated log output to the command prompt and
 * reschedule itself so that intermediate bu_log output produced during a long
 * ged_exec call (running in a worker thread) reaches the user in
 * near-real-time.
 */
static void
log_drain_callback(ClientData clientData)
{
    struct mged_state *s = (struct mged_state *)clientData;
    MGED_CK_STATE(s);
    /* Defensive guard for a timer already dispatched before shutdown
     * quiescence deletes the pending timer token. */
    if (mged_shutting_down(s))
	return;
    mged_pr_output(s->interp);
    /* Reschedule: 50 ms gives good responsiveness without unnecessary CPU use. */
    s->log_drain_timer = Tcl_CreateTimerHandler(50, log_drain_callback, clientData);
}


/**
 * Start the recurring log-drain timer.  Call once from mged_setup().
 */
void
mged_start_log_drain_timer(struct mged_state *s)
{
    MGED_CK_STATE(s);
    s->log_drain_timer = Tcl_CreateTimerHandler(50, log_drain_callback, (ClientData)s);
}


/**
 * Cancel the log-drain timer.  Call from mged_finish() before teardown.
 */
void
mged_stop_log_drain_timer(struct mged_state *s)
{
    MGED_CK_STATE(s);
    if (s->log_drain_timer) {
	Tcl_DeleteTimerHandler(s->log_drain_timer);
	s->log_drain_timer = NULL;
    }
}


/**
 * Release process-lifetime output buffers once no log hook or worker can use
 * them.  This is separate from mged_stop_log_drain_timer() because shutdown
 * must first remove the bu_log hook.
 */
void
mged_output_cleanup(void)
{
    bu_semaphore_acquire(MGED_SEM_LOG);
    bu_vls_free(&tcl_log_str);
    bu_vls_free(&tcl_output_cmd);
    bu_semaphore_release(MGED_SEM_LOG);
}


/**
 * bu_log hook: accumulates output from any thread into tcl_log_str under
 * MGED_SEM_LOG protection.  Never calls into the Tcl interpreter — that is
 * safe to do only from the main thread, and is done by mged_pr_output().
 *
 * This replaces the old gui_output that called Tcl_Eval directly, which
 * violated Tcl's threading model when bu_log was called from parallel worker
 * threads (e.g. during librt ray-tracing or geometry repair operations).
 */
int
gui_output(void *UNUSED(clientData), void *str)
{
    if (!str)
	return 0;

    bu_semaphore_acquire(MGED_SEM_LOG);
    bu_vls_printf(&tcl_log_str, "%s", (const char *)str);
    bu_semaphore_release(MGED_SEM_LOG);
    return (int)strlen((const char *)str);
}


/**
 * Drain accumulated bu_log output to the Tcl command prompt.
 *
 * Must only be called from the main (Tcl) thread.  Uses a copy-under-lock
 * pattern: the semaphore is held only long enough to copy and clear the
 * buffer; the (potentially slow / re-entrant) Tcl_Eval happens outside the
 * lock to avoid deadlocks.
 */
void
mged_pr_output(Tcl_Interp *interp)
{
    struct bu_vls tmp = BU_VLS_INIT_ZERO;
    struct bu_vls output_cmd = BU_VLS_INIT_ZERO;

    /* Grab and clear the accumulated text under the lock. */
    bu_semaphore_acquire(MGED_SEM_LOG);
    if (!bu_vls_strlen(&tcl_output_cmd))
	bu_vls_sprintf(&tcl_output_cmd, "output_callback");
    bu_vls_vlscat(&output_cmd, &tcl_output_cmd);
    if (bu_vls_strlen(&tcl_log_str)) {
	bu_vls_vlscat(&tmp, &tcl_log_str);
	bu_vls_trunc(&tcl_log_str, 0);
    }
    bu_semaphore_release(MGED_SEM_LOG);

    /* Deliver to the Tcl command prompt with no lock held. */
    if (bu_vls_strlen(&tmp)) {
	Tcl_DString tclcommand;
	Tcl_DStringInit(&tclcommand);
	(void)Tcl_DStringAppendElement(&tclcommand, bu_vls_cstr(&output_cmd));
	(void)Tcl_DStringAppendElement(&tclcommand, bu_vls_cstr(&tmp));
	Tcl_Obj *save_result = Tcl_GetObjResult(interp);
	Tcl_IncrRefCount(save_result);
	Tcl_Eval(interp, Tcl_DStringValue(&tclcommand));
	Tcl_SetObjResult(interp, save_result);
	Tcl_DecrRefCount(save_result);
	Tcl_DStringFree(&tclcommand);
    }

    bu_vls_free(&tmp);
    bu_vls_free(&output_cmd);
}


/**
 * C-callable wrapper for run_ged_async() for use from C translation units
 * such as chgview.c.
 *
 * Runs ged_exec(s->gedp, argc, argv) on a worker thread while the main
 * thread pumps the Tcl event loop, allowing intermediate bu_log output from
 * the command to be drained to the GUI in real-time via the log-drain timer.
 *
 * Falls back to a direct, synchronous ged_exec() in classic / non-interactive
 * mode, matching the behaviour of run_ged_async().
 */
int
mged_ged_exec_async(struct mged_state *s, int argc, const char *argv[])
{
    return run_ged_async(s, [&]() -> int {
	return ged_exec(s->gedp, argc, argv);
    });
}


int
mged_ged_exec_with_events(struct mged_state *s, int argc, const char *argv[])
{
    /* NIRT's I/O callbacks must remain on the Tcl owner thread.  Its
     * during-command callback services events while the request is pending. */
    return run_ged_async(s, [&]() -> int {
	return ged_exec(s->gedp, argc, argv);
    }, command_interrupt_mode::cooperative, false);
}



#define GED_OUTPUT do { \
    mged_pr_output(interpreter);\
    Tcl_AppendResult(interpreter, bu_vls_addr(s->gedp->ged_result_str), NULL); \
} while (0)


/* All remaining MGED command functions require C linkage because they are
 * called through Tcl command dispatch (function pointers stored with
 * Tcl_CreateCommand) and directly by name from other .c translation units. */
static int
mged_search_exec_ged(struct mged_state *s, Tcl_Interp *interp, int argc,
	const char **argv)
{
    MGED_CK_STATE(s);

    s->gedp->ged_skip_clbks++;
    int ret = ged_exec(s->gedp, argc, argv);
    s->gedp->ged_skip_clbks--;

    const char *result = bu_vls_cstr(s->gedp->ged_result_str);
    if (bu_vls_strlen(s->gedp->ged_result_str) > 0)
	Tcl_SetResult(interp, (char *)result, TCL_VOLATILE);
    bu_vls_trunc(s->gedp->ged_result_str, 0);

    if (ret & GED_UNKNOWN)
	return TCL_ERROR;
    return (ret == BRLCAD_OK) ? TCL_OK : TCL_ERROR;
}


int
mged_ged_draw_async(struct mged_state *s, int argc, const char *argv[])
{
    if (!mged_variables || mged_variables->mv_autosize)
	return mged_ged_exec_async(s, argc, argv);

    const char **draw_argv = (const char **)bu_calloc(argc + 2,
	sizeof(const char *), "MGED draw arguments");
    draw_argv[0] = argv[0];
    draw_argv[1] = "-R";
    for (int i = 1; i < argc; i++)
	draw_argv[i + 1] = argv[i];

    int ret = mged_ged_exec_async(s, argc + 1, draw_argv);
    bu_free(draw_argv, "MGED draw arguments");
    return ret;
}


/* Tcl command "_mged_ged_exec" registered inside the search interpreter.
 * Bridges unqualified commands handled by unknown to the GED command system. */
static int
mged_search_ged_exec(ClientData cd, Tcl_Interp *interp, int argc, const char **argv)
{
    struct mged_state *s = (struct mged_state *)cd;

    if (argc < 2) {
	Tcl_AppendResult(interp, "Usage: _mged_ged_exec cmd [args...]", (char *)NULL);
	return TCL_ERROR;
    }

    return mged_search_exec_ged(s, interp, argc - 1, argv + 1);
}


static int
mged_search_ged_cmd(ClientData cd, Tcl_Interp *interp, int argc, const char **argv)
{
    return mged_search_exec_ged((struct mged_state *)cd, interp, argc, argv);
}


static int
register_search_ged_commands(Tcl_Interp *interp, struct mged_state *s)
{
    const char * const *commands = NULL;
    size_t command_count = ged_cmd_list(&commands);

    for (size_t command_index = 0; command_index < command_count; command_index++) {
	Tcl_CmdInfo command_info;
	if (Tcl_GetCommandInfo(interp, commands[command_index], &command_info))
	    continue;
	if (Tcl_GetVar2Ex(interp, "auto_index", commands[command_index], TCL_GLOBAL_ONLY))
	    continue;
	if (!Tcl_CreateCommand(interp, commands[command_index], mged_search_ged_cmd,
		(ClientData)s, (Tcl_CmdDeleteProc *)NULL))
	    return TCL_ERROR;
    }

    return TCL_OK;
}


/* Create (or re-create) the secondary Tcl interpreter used exclusively for
 * search -exec script evaluation.  It is separate from the main GUI interp
 * so that Tcl_Eval can be called from the search worker thread without
 * conflicting with the main thread's interpreter.
 */
static Tcl_Interp *
_create_search_interp(struct mged_state *s)
{
    Tcl_Interp *search_interp = NULL;

    search_interp = Tcl_CreateInterp();

    /* Use plain Tcl_Init rather than the full tclcad_init.  The search interp
     * only needs:
     *   - core Tcl (proc, namespace, string, list, etc.) — available without
     *     any init call
     *   - the package/auto-load infrastructure so that 'proc' bodies replayed
     *     from the main interp can call package commands if needed
     *   - the canonical GED dispatcher, _mged_ged_exec bridge, and unknown
     *     forwarder (installed below)
     *
     * tclcad_init would additionally load Itcl, Ged_Init, etc.  In
     * Tcl 8.6 that causes global side-effects (shared literal tables, Itcl
     * class registries) that corrupt the per-thread Tcl object allocator of
     * the MAIN interpreter, causing a crash the next time the main interp
     * compiles a script.  GED commands in user procs are already handled by
     * the _mged_ged_exec → ged_exec bridge, so the full package suite is not
     * needed here. */
    if (Tcl_Init(search_interp) != TCL_OK) {
	bu_log("search interp: Tcl_Init error: %s\n",
	       Tcl_GetStringResult(search_interp));
	Tcl_DeleteInterp(search_interp);
	return NULL;
    }

    if (Bu_Init(search_interp) == TCL_ERROR || Bn_Init(search_interp) == TCL_ERROR) {
	bu_log("search interp: libbu/libbn Tcl init error: %s\n",
	       Tcl_GetStringResult(search_interp));
	Tcl_DeleteInterp(search_interp);
	return NULL;
    }

    /* Register the GED bridge command. */
    if (!Tcl_CreateCommand(search_interp, "_mged_ged_exec",
	    mged_search_ged_exec, (ClientData)s,
	    (Tcl_CmdDeleteProc *)NULL)) {
	bu_log("search interp: failed to register GED bridge: %s\n",
	       Tcl_GetStringResult(search_interp));
	Tcl_DeleteInterp(search_interp);
	return NULL;
    }

    /* Sync the main interp state (procs, variables, namespaces, aliases).
     * This must happen BEFORE installing the custom 'unknown' proc below,
     * because the snapshot includes the standard Tcl 'unknown' and replaying
     * it would overwrite our bridge if we installed it first. */
    Tcl_Obj *snap = NULL;
    if (s->search_snapshot) {
	snap = Tcl_NewStringObj(s->search_snapshot, s->search_snapshot_len);
	Tcl_IncrRefCount(snap);
    } else if (!s->cmd_running) {
	/* Synchronous callers own the main interpreter and may snapshot it here.
	 * An asynchronous worker must only use the snapshot captured by cmd_search. */
	snap = BuildInterpSnapshot(s->interp);
    }

    if (!snap) {
	bu_log("search interp: no main interpreter snapshot is available\n");
    } else {
	if (ReplayInterpSnapshot(search_interp, snap) != TCL_OK)
	    bu_log("search interp: snapshot replay error: %s\n",
		   Tcl_GetStringResult(search_interp));
	Tcl_DecrRefCount(snap);
    }

    /* Native commands are not part of the interpreter snapshot.  Register
     * the canonical raw GED dispatcher explicitly on the worker thread. */
    if (mged_register_ged_cmd_namespace(search_interp, mged_search_ged_cmd,
	    (ClientData)s) != TCL_OK) {
	bu_log("search interp: failed to register GED namespace: %s\n",
	       Tcl_GetStringResult(search_interp));
	Tcl_DeleteInterp(search_interp);
	return NULL;
    }

    /* Native GED commands are not part of the interpreter snapshot.  Add
     * shims for commands that do not conflict with Tcl or indexed procedures
     * so scripts can both invoke them and discover them with info command. */
    if (register_search_ged_commands(search_interp, s) != TCL_OK) {
	bu_log("search interp: failed to register GED commands: %s\n",
	       Tcl_GetStringResult(search_interp));
	Tcl_DeleteInterp(search_interp);
	return NULL;
    }

    /* Override the Tcl 'unknown' handler AFTER snapshot replay.  Preserve
     * Tcl's autoload behavior for indexed MGED procedures before forwarding
     * unresolved commands to GED.  Installing it here ensures the snapshot's
     * standard Tcl 'unknown' does not overwrite this bridge. */
    if (Tcl_Eval(search_interp,
		 "proc unknown {cmd args} {\n"
		 "    if {[auto_load $cmd [uplevel 1 {namespace current}]]} {\n"
		 "        return [uplevel 1 [list $cmd {*}$args]]\n"
		 "    }\n"
		 "    _mged_ged_exec $cmd {*}$args\n"
		 "}") != TCL_OK) {
	bu_log("search interp: failed to install unknown proc: %s\n",
	       Tcl_GetStringResult(search_interp));
    }

    return search_interp;
}


static void
_clear_search_snapshot(struct mged_state *s)
{
    if (s->search_snapshot)
	bu_free(s->search_snapshot, "search Tcl snapshot");
    s->search_snapshot = NULL;
    s->search_snapshot_len = 0;
}


/* Return true if a search might contain an -exec expression.  Search rebuilds
 * its expression from argv before parsing it, so inspect every argument for
 * the option spelling rather than requiring an exact argv match.  This is
 * deliberately conservative: a false positive only retains the existing Tcl
 * setup cost, while an actual -exec must never run without the worker-owned
 * interpreter on platforms with strict Tcl thread ownership (notably
 * Windows). */
static int
_search_may_exec(int argc, const char *argv[])
{
    if (!argv)
	return 0;

    for (int i = 1; i < argc; i++) {
	if (argv[i] && strstr(argv[i], "-exec"))
	    return 1;
    }

    return 0;
}


/* Capture on the main Tcl thread.  Tcl objects are not transferred between
 * threads; only the snapshot's canonical list string crosses to the worker. */
static int
_capture_search_snapshot(struct mged_state *s)
{
    _clear_search_snapshot(s);

    Tcl_Obj *snapshot = BuildInterpSnapshot(s->interp);
    if (!snapshot)
	return TCL_ERROR;

    int len = 0;
    const char *str = Tcl_GetStringFromObj(snapshot, &len);
    s->search_snapshot = (char *)bu_malloc((size_t)len + 1, "search Tcl snapshot");
    memcpy(s->search_snapshot, str, (size_t)len);
    s->search_snapshot[len] = '\0';
    s->search_snapshot_len = len;
    Tcl_DecrRefCount(snapshot);
    return TCL_OK;
}


/* Execute one -exec invocation in the command-owned search interpreter. */
static int
_exec_in_search_interp(Tcl_Interp *search_interp, int argc, const char *argv[])
{
    /* Sanity check: argc=0 means there's nothing to evaluate. */
    if (argc < 1 || !argv || !argv[0])
	return 1;

    Tcl_Obj **objv = (Tcl_Obj **)bu_calloc(argc, sizeof(Tcl_Obj *), "search tcl objv");
    for (int i = 0; i < argc; i++) {
	objv[i] = Tcl_NewStringObj(argv[i] ? argv[i] : "", -1);
	Tcl_IncrRefCount(objv[i]);
    }
    int tcl_ret = Tcl_EvalObjv(search_interp, argc, objv, 0);
    for (int i = 0; i < argc; i++)
	Tcl_DecrRefCount(objv[i]);
    bu_free(objv, "search tcl objv");

    const char *tcl_result = Tcl_GetStringResult(search_interp);
    if (tcl_result && *tcl_result) {
	size_t rlen = strlen(tcl_result);
	bu_log("%s%s", tcl_result, tcl_result[rlen-1] == '\n' ? "" : "\n");
    }
    Tcl_ResetResult(search_interp);

    return tcl_ret == TCL_OK;
}


/**
 * PRE-execution callback for the "search" command.
 *
 * A search with -exec gets one interpreter owned by the active command.  It
 * is created and destroyed on the command thread, reused for each match, and
 * never exposed to the GUI thread.  run_ged_async also destroys it if search
 * exits without invoking the POST callback.
 */
int
mged_search_pre_clbk(int argc, const char **argv,
                     void *UNUSED(u1), void *u2)
{
    struct mged_state *s = (struct mged_state *)u2;
    AsyncCommandState *command_state = active_command_state(s);
    MGED_CK_STATE(s);

    if (!command_state) {
	bu_log("search interp: no active command state\n");
	return BRLCAD_ERROR;
    }

    if (command_state->search_interp) {
	bu_log("search interp: discarding an unexpected interpreter\n");
	delete_search_interp(command_state);
    }

    if (!_search_may_exec(argc, argv))
	return BRLCAD_OK;

    command_state->search_interp = _create_search_interp(s);
    return command_state->search_interp ? BRLCAD_OK : BRLCAD_ERROR;
}


/**
 * POST-execution callback for the "search" command.
 *
 * Destroy the command-owned interpreter on the thread that created it.
 */
int
mged_search_post_clbk(int argc, const char **argv,
                      void *UNUSED(u1), void *u2)
{
    struct mged_state *s = (struct mged_state *)u2;
    AsyncCommandState *command_state = active_command_state(s);
    MGED_CK_STATE(s);

    if (!command_state) {
	bu_log("search interp: no active command state during cleanup\n");
	return BRLCAD_ERROR;
    }

    if (!_search_may_exec(argc, argv)) {
	if (command_state->search_interp) {
	    bu_log("search interp: discarding an unexpected interpreter\n");
	    delete_search_interp(command_state);
	    return BRLCAD_ERROR;
	}
	return BRLCAD_OK;
    }

    if (!command_state->search_interp) {
	bu_log("search interp: execution interpreter was not created\n");
	return BRLCAD_ERROR;
    }

    delete_search_interp(command_state);
    return BRLCAD_OK;
}


/**
 * Evaluate a search -exec command without crossing Tcl thread ownership.
 *
 * In interactive MGED the main thread pumps events while the search runs on
 * a worker.  Tcl interpreters may only be used by their owning thread, so the
 * active command owns a secondary interpreter created on the worker.  Its
 * custom unknown command forwards GED operations through _mged_ged_exec.
 * Display callbacks are separately marshalled to the GUI thread.
 *
 * The secondary interpreter is initialized with Tcl only. It creates no GED
 * object and therefore cannot replace libtclcad interpreter-local state. If
 * initialization is unavailable, use a temporary interpreter and finally a
 * direct GED call so -exec retains its historical fallback behavior.
 */
int
mged_db_search_callback(int argc, const char *argv[], void *UNUSED(u1), void *u2)
{
    struct mged_state *s = (struct mged_state *)u2;
    AsyncCommandState *command_state = active_command_state(s);
    MGED_CK_STATE(s);

    if (mged_command_interrupted(s))
	return 0;

    if (command_state && command_state->search_interp)
	return _exec_in_search_interp(command_state->search_interp, argc, argv);

    // Fallback path: no lifecycle-scoped interp available (either init failed
    // in mged_search_pre_clbk, or the PRE callback was not registered).
    // Create a temporary interpreter for this call only, then destroy it.
    Tcl_Interp *tmp_interp = _create_search_interp(s);

    if (tmp_interp) {
	int ret = _exec_in_search_interp(tmp_interp, argc, argv);
	Tcl_DeleteInterp(tmp_interp);
	return ret;
    }

    // Last-resort fallback: execute directly as a GED command without Tcl.
    s->gedp->ged_skip_clbks++;
    int ret = ged_exec(s->gedp, argc, argv);
    s->gedp->ged_skip_clbks--;

    const char *result = bu_vls_cstr(s->gedp->ged_result_str);
    int len = (int)bu_vls_strlen(s->gedp->ged_result_str);
    if (len > 0)
	bu_log("%s%s", result, result[len-1] == '\n' ? "" : "\n");
    bu_vls_trunc(s->gedp->ged_result_str, 0);

    return ret == BRLCAD_OK;
}

struct CloneProgressData {
    Tcl_Interp *interp;
    const char *current;
    const char *total;
};


static void
mged_clone_progress_on_gui_thread(void *data_ptr)
{
    CloneProgressData *data = static_cast<CloneProgressData *>(data_ptr);
    Tcl_Obj *prefix = Tcl_GetVar2Ex(data->interp, "clone_progress_callback",
	    NULL, TCL_GLOBAL_ONLY);
    if (!prefix)
	return;

    Tcl_Obj *command = Tcl_DuplicateObj(prefix);
    Tcl_IncrRefCount(command);
    Tcl_ListObjAppendElement(data->interp, command,
	    Tcl_NewStringObj(data->current, -1));
    Tcl_ListObjAppendElement(data->interp, command,
	    Tcl_NewStringObj(data->total, -1));
    if (Tcl_EvalObjEx(data->interp, command, TCL_EVAL_GLOBAL) != TCL_OK) {
	bu_log("clone progress callback failed: %s\n",
		Tcl_GetStringResult(data->interp));
    }
    Tcl_DecrRefCount(command);
    Tcl_ResetResult(data->interp);
}


int
mged_clone_during_callback(int argc, const char **argv,
			   void *UNUSED(u1), void *u2)
{
    struct mged_state *s = static_cast<struct mged_state *>(u2);
    MGED_CK_STATE(s);

    /* Clone runs on a GED worker in interactive MGED.  Tcl interpreters and
     * Tk widgets are thread-affine, so evaluating the optional progress
     * command must be marshalled back to the GUI thread. */
    CloneProgressData data = {
	s->interp,
	(argc >= 3) ? argv[2] : "0",
	(argc >= 4) ? argv[3] : "0"
    };
    mged_run_on_gui_thread(s, mged_clone_progress_on_gui_thread, &data);

    return 1;
}


int
cmd_ged_edit_wrapper(ClientData clientData, Tcl_Interp *interpreter, int argc, const char *argv[])
{
    int ret;
    const char *av[3];
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;

    if (s->gedp == GED_NULL)
	return TCL_OK;

    ret = run_ged_async(s, [&]() -> int { return (*ctp->ged_func)(s->gedp, argc, (const char **)argv); });
    GED_OUTPUT;

    if (ret & GED_HELP)
	return TCL_OK;

    if (ret)
	return TCL_ERROR;

    av[0] = "draw";
    av[1] = argv[argc-1];
    av[2] = NULL;
    cmd_draw(clientData, interpreter, 2, av);

    return TCL_OK;
}

/**
 * Wrapper for the Mged simulate command : draws argv[argc-1] after execution.
 * When an output file is specified (--output/-o) and no explicit view
 * orientation has been given, the current MGED view is injected so that
 * the rendered animation reflects what the user sees on screen.
 *
 */
int
cmd_ged_simulate_wrapper(ClientData clientData, Tcl_Interp *interpreter, int argc, const char *argv[])
{
    int ret;
    const char *av[3];
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;

    if (s->gedp == GED_NULL)
	return TCL_OK;

    /* ---------------------------------------------------------------- */
    /* Inject current MGED view when animation is requested but the     */
    /* user has not already supplied a view orientation.                 */
    /* ---------------------------------------------------------------- */
    int   has_output  = 0; /* --output/-o present in argv */
    int   has_view    = 0; /* --view-quat, --view-ae, or --view-eye present */
    int   new_argc    = argc;
    const char **new_argv = argv;
    char **injected_argv = NULL;   /* heap-allocated extended argv */
    /* Extra string buffers for injected arguments */
    char  quat_buf[128]   = {'\0'};
    char  eye_buf[128]    = {'\0'};
    char  size_buf[64]    = {'\0'};

    for (int i = 1; i < argc; ++i) {
	if (BU_STR_EQUIV(argv[i], "--output") || BU_STR_EQUIV(argv[i], "-o")
	    || (!bu_strncmp(argv[i], "--output=", 9))
	    || (!bu_strncmp(argv[i], "-o", 2) && argv[i][2] != '\0'))
	    has_output = 1;
	if (BU_STR_EQUIV(argv[i], "--view-quat")
	    || BU_STR_EQUIV(argv[i], "--view-ae")
	    || BU_STR_EQUIV(argv[i], "--view-eye")
	    || (!bu_strncmp(argv[i], "--view-quat=", 12))
	    || (!bu_strncmp(argv[i], "--view-ae=",  10))
	    || (!bu_strncmp(argv[i], "--view-eye=", 11)))
	    has_view = 1;
    }

    struct ged_view_context *view_ctx = s->gedp ? ged_view_active_ctx(s->gedp) : NULL;
    if (has_output && !has_view && view_ctx) {
	quat_t quat;
	point_t eye_pos;
	fastf_t view_size;

	struct bv *view = mged_view_context_view(view_ctx);
	bv_orientation_quat_get(quat, view);
	bv_eye_pos_get(eye_pos, view);
	view_size = bv_size_get(view);

	/* Build "--view-quat=x,y,z,w" argument */
	snprintf(quat_buf, sizeof(quat_buf),
		 "--view-quat=%.10g,%.10g,%.10g,%.10g",
		 quat[0], quat[1], quat[2], quat[3]);

	/* Build "--view-eye=x,y,z" argument */
	snprintf(eye_buf, sizeof(eye_buf),
		 "--view-eye=%.6g,%.6g,%.6g",
		 eye_pos[0], eye_pos[1], eye_pos[2]);

	/* Build "--view-size=S" argument */
	snprintf(size_buf, sizeof(size_buf), "--view-size=%.6g", view_size);

	new_argc = argc + 3; /* three extra arguments */
	injected_argv = (char **)bu_calloc((size_t)(new_argc + 1),
					   sizeof(char *), "sim injected argv");
	/* argv[0] = command name */
	injected_argv[0] = (char *)argv[0];
	/* Insert the three view arguments after argv[0] */
	injected_argv[1] = quat_buf;
	injected_argv[2] = eye_buf;
	injected_argv[3] = size_buf;
	for (int i = 1; i < argc; ++i)
	    injected_argv[i + 3] = (char *)argv[i];
	injected_argv[new_argc] = NULL;

	new_argv = (const char **)injected_argv;
    }

    ret = run_ged_async(s, [&]() -> int { return (*ctp->ged_func)(s->gedp, new_argc, (const char **)new_argv); });
    GED_OUTPUT;

    if (injected_argv) {
	bu_free(injected_argv, "sim injected argv");
	injected_argv = NULL;
    }

    if (ret & GED_HELP)
	return TCL_OK;

    if (ret)
	return TCL_ERROR;

    av[0] = "draw";
    av[1] = argv[1];
    av[2] = NULL;
    cmd_draw(clientData, interpreter, 2, av);


    return TCL_OK;
}


int
cmd_ged_info_wrapper(ClientData clientData, Tcl_Interp *interpreter, int argc, const char *argv[])
{
    const char **av;
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;
    struct ged_scene_occurrence_info hrec;
    int have_highlight = mged_highlight_shape_record(s, &hrec);

    if (s->gedp == GED_NULL)
	return TCL_OK;

    if (argc >= 2) {
	(void)run_ged_async(s, [&]() -> int { return (*ctp->ged_func)(s->gedp, argc, (const char **)argv); });
	GED_OUTPUT;
    } else {
	if ((argc == 1) && (s->global_editing_state == ST_S_EDIT)) {
	    argc = 2;
	    av = (const char **)bu_malloc(sizeof(char *)*(argc + 1), "f_list: av");
	    av[0] = (const char *)argv[0];
	    if (have_highlight && hrec.fullpath && hrec.fullpath->fp_len > 0) {
		struct directory *ldp = DB_FULL_PATH_GET(hrec.fullpath, hrec.fullpath->fp_len - 1);
		if (ldp && ldp->d_namep) {
		    av[1] = (const char *)ldp->d_namep;
		    av[argc] = (const char *)NULL;
		    (void)run_ged_async(s, [&]() -> int { return (*ctp->ged_func)(s->gedp, argc, (const char **)av); });
		    GED_OUTPUT;
		}
	    }
	    bu_free((void *)av, "cmd_ged_info_wrapper: av");
	} else {
	    (void)run_ged_async(s, [&]() -> int { return (*ctp->ged_func)(s->gedp, argc, (const char **)argv); });
	    GED_OUTPUT;
	}
    }

    return TCL_OK;
}


int
cmd_ged_erase_wrapper(ClientData clientData, Tcl_Interp *interpreter, int argc, const char *argv[])
{
    int ret;
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;

    if (s->gedp == GED_NULL)
	return TCL_OK;

    ret = run_ged_async(s, [&]() -> int { return (*ctp->ged_func)(s->gedp, argc, (const char **)argv); });
    GED_OUTPUT;

    if (ret)
	return TCL_ERROR;

    solid_list_callback(s);
    mged_refresh_request_all(s, GED_VIEW_REFRESH_ALL);
    mged_display_repaint_request(s->mged_curr_display, MGED_REPAINT_INTERACTION);

    return TCL_OK;
}


int
cmd_ged_gqa(ClientData clientData, Tcl_Interp *interpreter, int argc, const char *argv[])
{
    static const char *gqa_options = "A:a:de:f:g:Gn:N:p:P:qrS:t:U:u:vV:W:h?";
    char **vp;
    int i;
    int option;
    int ret;
    bool plot_in_view = false;
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;
    size_t args;
    int gd_rt_cmd_len = 0;
    char **gd_rt_cmd = NULL;

    if (s->gedp == GED_NULL)
	return TCL_OK;

    args = argc + 2 + ged_who_argc(s->gedp);
    gd_rt_cmd = (char **)bu_calloc(args, sizeof(char *), "alloc gd_rt_cmd");

    vp = &gd_rt_cmd[0];

    /* Locate the first object without mistaking separate option values for
     * geometry names.  ged_gqa_core() will perform the authoritative parse. */
    char *saved_optarg = bu_optarg;
    int saved_opterr = bu_opterr;
    int saved_optopt = bu_optopt;
    int saved_optind = bu_optind;
    bu_opterr = 0;
    bu_optind = 1;
    while ((option = bu_getopt(argc, (char * const *)argv, gqa_options)) != -1) {
	if (option == 'A' && bu_optarg && strchr(bu_optarg, 'p'))
	    plot_in_view = true;
    }
    i = bu_optind;
    bu_optarg = saved_optarg;
    bu_opterr = saved_opterr;
    bu_optopt = saved_optopt;
    bu_optind = saved_optind;

    /* Grab command name and all options, including separate values. */
    *vp++ = (char *)argv[0];
    for (int option_index = 1; option_index < i; option_index++)
	*vp++ = (char *)argv[option_index];

    /*
     * Append remaining args, if any. Otherwise, append currently
     * displayed objects.
     */
    if (i < argc) {
	while (i < argc)
	    *vp++ = (char *)argv[i++];
	gd_rt_cmd_len = vp - gd_rt_cmd;
	*vp = 0;
	vp = &gd_rt_cmd[0];
	while (*vp)
	    bu_vls_printf(s->gedp->ged_result_str, "%s ", *vp++);

	bu_vls_printf(s->gedp->ged_result_str, "\n");
    } else {
	gd_rt_cmd_len = vp - gd_rt_cmd;
	gd_rt_cmd_len += ged_who_argv(s->gedp, vp, (const char **)&gd_rt_cmd[args]);
    }

    /* In-view plotting creates display objects and invokes MGED's display
     * manager callbacks.  Keep that work on the GUI thread while preserving
     * asynchronous execution for analyses that only produce reports/files. */
    if (plot_in_view)
	ret = (*ctp->ged_func)(s->gedp, gd_rt_cmd_len, (const char **)gd_rt_cmd);
    else
	ret = run_ged_async(s, [&]() -> int { return (*ctp->ged_func)(s->gedp, gd_rt_cmd_len, (const char **)gd_rt_cmd); });
    GED_OUTPUT;

    bu_free(gd_rt_cmd, "free gd_rt_cmd");

    if (ret & GED_HELP)
	return TCL_OK;

    if (ret)
	return TCL_ERROR;

    mged_refresh_request_all(s, GED_VIEW_REFRESH_ALL);
    mged_display_repaint_request(s->mged_curr_display, MGED_REPAINT_INTERACTION);

    return TCL_OK;
}


int
cmd_ged_in(ClientData clientData, Tcl_Interp *interpreter, int argc, const char *argv[])
{
    int ret;
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;
    const char *new_cmd[3];
    int c;
    int do_solid_edit = 0;
    int dont_draw = 0;

    if (s->gedp == GED_NULL)
	return TCL_OK;

    /* Parse options. */
    bu_optind = 1; /* re-init bu_getopt() */
    bu_opterr = 0; /* suppress bu_getopt()'s error message */
    while ((c=bu_getopt(argc, (char * const *)argv, "sf")) != -1) {
	switch (c) {
	    case 's':
		do_solid_edit = 1;
		break;
	    case 'f':
		dont_draw = 1;
		break;
	    default:
		{
		    struct bu_vls tmp_vls = BU_VLS_INIT_ZERO;

		    bu_vls_printf(&tmp_vls, "in: option '%c' unknown\n", bu_optopt);
		    Tcl_AppendResult(interpreter, bu_vls_addr(&tmp_vls), (char *)NULL);
		    bu_vls_free(&tmp_vls);
		}

		break;
	}
    }

    if (bu_optind > 1) {
	int offset = bu_optind - 1;
	// we've handled the flags - remove them but keep the rest of the string intact
	for (int i = 1; i < argc - offset; i++) {
	    argv[i] = argv[i + offset];
	}
	// null out the rest
	for (int i = argc - offset; i < argc; i++) {
	    argv[i] = NULL;
	}

	// update count
	argc -= offset;
    }

    ret = run_ged_async(s, [&]() -> int { return (*ctp->ged_func)(s->gedp, argc, (const char **)argv); });
    if (ret & GED_MORE) {
	Tcl_AppendResult(interpreter, MORE_ARGS_STR, NULL);
	Tcl_AppendResult(interpreter, bu_vls_addr(s->gedp->ged_result_str), NULL);
    } else {
	GED_OUTPUT;
    }

    if (dont_draw) {
	if (ret & GED_HELP || ret == BRLCAD_OK)
	    return TCL_OK;

	return TCL_ERROR;
    }

    if (ret & GED_HELP)
	return TCL_OK;

    if (ret)
	return TCL_ERROR;

    /* draw the newly "made" solid */
    new_cmd[0] = "draw";
    new_cmd[1] = argv[1];
    new_cmd[2] = (char *)NULL;
    (void)cmd_draw(clientData, interpreter, 2, new_cmd);

    if (do_solid_edit) {
	struct bu_vls sed_cmd = BU_VLS_INIT_ZERO;
	bu_vls_sprintf(&sed_cmd, "sed %s", argv[1]);

	/* Also kick off solid edit mode */
	Tcl_Eval(interpreter, bu_vls_cstr(&sed_cmd));

	bu_vls_free(&sed_cmd);
    }
    return TCL_OK;
}

int
cmd_ged_inside(ClientData clientData, Tcl_Interp *interpreter, int argc, const char *argv[])
{
    int ret;
    int arg;
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;
    const char *new_cmd[3];
    struct rt_db_internal intern;
    struct ged_scene_occurrence_info hrec;
    int have_highlight = mged_highlight_shape_record(s, &hrec);

    if (s->gedp == GED_NULL)
	return TCL_OK;

    if (setjmp(jmp_env) == 0)
	(void)signal(SIGINT, sig3);  /* allow interrupts */
    else
	return TCL_OK;

    RT_DB_INTERNAL_INIT(&intern);

    if (s->global_editing_state == ST_S_EDIT) {
	/* solid edit mode */
	/* apply MEDIT(s)->e_mat editing to parameters */
	struct directory *outdp = RT_DIR_NULL;
	transform_editing_solid(s, &intern, MEDIT(s)->e_mat, &MEDIT(s)->es_int, 0);
	if (have_highlight && hrec.fullpath && hrec.fullpath->fp_len > 0) {
	    outdp = DB_FULL_PATH_GET(hrec.fullpath, hrec.fullpath->fp_len - 1);
	}

	if (argc < 2) {
	    Tcl_AppendResult(interpreter, "You are in Primitive Edit mode, using edited primitive as outside primitive: ", (char *)NULL);
	    add_solid_record_path_to_result(interpreter, have_highlight ? &hrec : NULL);
	    Tcl_AppendResult(interpreter, "\n", (char *)NULL);
	}

	arg = 1;
	if (outdp) {
	    ret = ged_inside_internal(s->gedp, &intern, argc, argv, arg, outdp->d_namep);
	} else {
	    ret = TCL_ERROR;
	}
    }  else if (s->global_editing_state == ST_O_EDIT) {
	mat_t newmat;
	struct directory *outdp = RT_DIR_NULL;

	/* object edit mode */
	if (have_highlight && hrec.evaluated_region) {
	    Tcl_AppendResult(interpreter, "Cannot find inside of a processed (E'd) region\n",
			     (char *)NULL);
	    (void)signal(SIGINT, SIG_IGN);
	    return TCL_ERROR;
	}
	/* use the solid at bottom of path (key solid) */
	/* apply MEDIT(s)->e_mat and MEDIT(s)->model_changes editing to parameters */
	bn_mat_mul(newmat, MEDIT(s)->model_changes, MEDIT(s)->e_mat);
	transform_editing_solid(s, &intern, newmat, &MEDIT(s)->es_int, 0);
	if (have_highlight && hrec.fullpath && hrec.fullpath->fp_len > 0) {
	    outdp = DB_FULL_PATH_GET(hrec.fullpath, hrec.fullpath->fp_len - 1);
	}

	if (have_highlight && argc < 2) {
	    Tcl_AppendResult(interpreter, "You are in Object Edit mode, using key solid as outside solid: ", (char *)NULL);
	    add_solid_record_path_to_result(interpreter, &hrec);
	    Tcl_AppendResult(interpreter, "\n", (char *)NULL);
	}

	arg = 1;
	if (outdp) {
	    ret = ged_inside_internal(s->gedp, &intern, argc, argv, arg, outdp->d_namep);
	} else {
	    ret = TCL_ERROR;
	}
    } else {
	arg = 2;
	ret = ged_exec(s->gedp, argc, (const char **)argv);
    }

    if (ret & GED_MORE) {
	Tcl_AppendResult(interpreter, MORE_ARGS_STR, NULL);
	Tcl_AppendResult(interpreter, bu_vls_addr(s->gedp->ged_result_str), NULL);
    } else {
	GED_OUTPUT;
    }

    if (ret & GED_HELP) {
	(void)signal(SIGINT, SIG_IGN);
	return TCL_OK;
    }

    if (ret) {
	(void)signal(SIGINT, SIG_IGN);
	return TCL_ERROR;
    }

    /* draw the "inside" solid */
    new_cmd[0] = "draw";
    new_cmd[1] = argv[arg];
    new_cmd[2] = (char *)NULL;
    (void)cmd_draw(clientData, interpreter, 2, new_cmd);

    (void)signal(SIGINT, SIG_IGN);

    return TCL_OK;
}


int
cmd_ged_more_wrapper(ClientData clientData, Tcl_Interp *interpreter, int argc, const char *argv[])
{
    int ret;
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;
    const char *new_cmd[3];

    if (s->gedp == GED_NULL)
	return TCL_OK;

    if (setjmp(jmp_env) == 0)
	(void)signal(SIGINT, sig3);  /* allow interrupts */
    else
	return TCL_OK;

    ret = (*ctp->ged_func)(s->gedp, argc, (const char **)argv);
    if (ret & GED_MORE) {
	Tcl_AppendResult(interpreter, MORE_ARGS_STR, NULL);
	Tcl_AppendResult(interpreter, bu_vls_addr(s->gedp->ged_result_str), NULL);
    } else {
	GED_OUTPUT;
    }

    if (ret & GED_HELP)
	return TCL_OK;

    if (ret)
	return TCL_ERROR;

    /* FIXME: this wrapper shouldn't be aware of individual commands.
     * presently needed to draw the changed arg for a limited set of
     * commands.
     */
    new_cmd[0] = "draw";
    if (BU_STR_EQUAL(argv[0], "3ptarb") || BU_STR_EQUAL(argv[0], "rfarb"))
	new_cmd[1] = argv[1];
    else if (BU_STR_EQUAL(argv[0], "inside"))
	new_cmd[1] = argv[2];
    else {
	(void)signal(SIGINT, SIG_IGN);
	return TCL_OK;
    }

    new_cmd[2] = (char *)NULL;
    (void)cmd_draw(clientData, interpreter, 2, new_cmd);

    (void)signal(SIGINT, SIG_IGN);

    return TCL_OK;
}


int
cmd_ged_plain_wrapper(ClientData clientData, Tcl_Interp *interpreter, int argc, const char *argv[])
{
    int ret;
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;

    if (s->gedp == GED_NULL)
	return TCL_OK;

    ret = run_ged_async(s, [&]() -> int { return (*ctp->ged_func)(s->gedp, argc, (const char **)argv); });

/* This code is for debugging/testing the new ged return mechanism */
#if 0
    {
	int r_loop = 0;
	size_t result_cnt = 0;

	result_cnt = ged_results_count(s->gedp->ged_results);
	if (result_cnt > 0) {
	    bu_log("Results container holds results(%d):\n", result_cnt);
	    for (r_loop = 0; r_loop < (int)result_cnt; r_loop++) {
		bu_log("%s\n", ged_results_get(s->gedp->ged_results, r_loop));
	    }
	}
    }
#endif

    if (ret & GED_MORE) {
	Tcl_AppendResult(interpreter, MORE_ARGS_STR, NULL);
	Tcl_AppendResult(interpreter, bu_vls_addr(s->gedp->ged_result_str), NULL);
    } else {
	GED_OUTPUT;
    }

    /* redraw any objects specified that are already drawn */
    if (argc > 1) {
	struct bu_vls rcache = BU_VLS_INIT_ZERO;
	int who_ret;
	const char *who_cmd[1] = {"who"};

	/* Stash previous result string state so who cmd doesn't replace it */
	bu_vls_sprintf(&rcache, "%s", bu_vls_addr(s->gedp->ged_result_str));

	who_ret = ged_exec_who(s->gedp, 1, who_cmd);
	if (who_ret == BRLCAD_OK) {
	    /* worst possible is a bunch of 1-char names, allocate and
	     * split into an argv accordingly.
	     */

	    int i, j;
	    char *str = bu_strdup(bu_vls_addr(s->gedp->ged_result_str));
	    size_t who_argc = (bu_vls_strlen(s->gedp->ged_result_str) / 2) + 1;
	    char **who_argv = (char **)bu_calloc(who_argc+1, sizeof(char *), "who_argv");

	    who_ret = bu_argv_from_string(who_argv, who_argc, str);
	    for (i=0; i < who_ret; i++) {
		for (j=1; j < argc; j++) {
		    /* compare all displayed to all argv items, see if
		     * we find any matches...
		     */
		    if (BU_STR_EQUAL(who_argv[i], argv[j])) {
			/* FOUND A MATCH! */

			const char *draw_cmd[3] = {"draw", NULL, NULL};
			draw_cmd[1] = who_argv[i];
			(void)cmd_draw(clientData, interpreter, 2, draw_cmd);
		    }
		}
	    }

	    bu_free(who_argv, "who_argv");
	    bu_free(str, "result strdup");
	}

	/* Restore ged result str */
	bu_vls_sprintf(s->gedp->ged_result_str, "%s", bu_vls_addr(&rcache));
	bu_vls_free(&rcache);
    }

    if (ret & GED_HELP || ret == BRLCAD_OK)
	return TCL_OK;

    return TCL_ERROR;
}


int
cmd_ged_view_wrapper(ClientData clientData, Tcl_Interp *interpreter, int argc, const char *argv[])
{
    int ret;
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;

    if (s->gedp == GED_NULL)
	return TCL_OK;

    if (!ged_view_active_ctx(s->gedp))
	ged_view_active_ctx_set(s->gedp, view_state->vs_gvp);

    ret = run_ged_async(s, [&]() -> int { return (*ctp->ged_func)(s->gedp, argc, (const char **)argv); });
    GED_OUTPUT;

    if (ret & GED_HELP)
	return TCL_OK;

    if (ret)
	return TCL_ERROR;

    (void)mged_svbase(s);
    mged_refresh_request_view(s, view_state, GED_VIEW_REFRESH_VIEW);
    mged_display_repaint_request(s->mged_curr_display,
	MGED_REPAINT_VIEW_RECORD);

    return TCL_OK;
}


int
cmd_ged_display_wrapper(ClientData clientData, Tcl_Interp *interpreter, int argc, const char *argv[])
{
    int ret;
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;

    if (s->gedp == GED_NULL)
	return TCL_OK;

    if (setjmp(jmp_env) == 0)
	(void)signal(SIGINT, sig3);  /* allow interrupts */
    else
	return TCL_OK;

    struct ged_view_context *active_view_ctx = ged_view_active_ctx(s->gedp);
    if (!active_view_ctx) {
	ged_view_active_ctx_set(s->gedp, view_state->vs_gvp);
	active_view_ctx = ged_view_active_ctx(s->gedp);
    }

    ret = (*ctp->ged_func)(s->gedp, argc, (const char **)argv);
    GED_OUTPUT;

    (void)signal(SIGINT, SIG_IGN);

    if (ret & GED_HELP || ret == BRLCAD_OK)
	return TCL_OK;

    return TCL_ERROR;
}


/**
 * Screengrab wrapper: forces a render via refresh(s) so that the
 * graphics endpoint has current pixel data before we call the GED
 * screengrab function.  This is necessary in -c (batch) mode where
 * the Tcl event loop never fires and refresh() would otherwise not
 * be called before getDisplayImage().
 */
/* Ensure the view has a display endpoint capable of rendering + readback.  If
 * none exists (headless mged, e.g. `mged -c`), attach an offscreen software
 * "headless" endpoint so screengrab can capture the scene.  Returns 1 if the
 * view has (or now has) a usable endpoint.  No-op when a real (Tk) endpoint is
 * already attached. */
static int
mged_headless_endpoint_ensure(struct mged_state *s, struct ged_view_context *view_ctx)
{
    if (!s || !view_ctx)
	return 0;

    bobol_display_endpoint_t *endpoint =
	ged_view_context_obol_endpoint_get(view_ctx);

    const struct bv *view =
	bv_context_view_const((const struct bv_context *)view_ctx);
    unsigned int width = (view && bv_width_get(view) > 0) ?
	(unsigned int)bv_width_get(view) : 512u;
    unsigned int height = (view && bv_height_get(view) > 0) ?
	(unsigned int)bv_height_get(view) : 512u;

    if (endpoint) {
	const char *factory = bobol_display_endpoint_host_factory_name(endpoint);
	if (factory) {
	    /* A real (Tk) endpoint is already present -- leave it alone. */
	    if (!BU_STR_EQUAL(factory, "headless"))
		return 1;
	    return bobol_display_endpoint_resize(endpoint, width, height, 1.0);
	}
    } else {
	endpoint = bobol_display_endpoint_create(NULL, 0);
	if (!endpoint)
	    return 0;
	if (!ged_view_context_obol_endpoint_set(view_ctx, endpoint, 1)) {
	    bobol_display_endpoint_destroy(endpoint);
	    return 0;
	}
    }

    (void)bobol_headless_host_factory_register();

    struct bobol_host_desc desc{};
    desc.struct_size = sizeof(desc);
    desc.mode = BOBOL_HOST_MODE_HEADLESS;
    desc.width = width;
    desc.height = height;
    desc.device_pixel_ratio = 1.0;
    desc.required_capabilities = BOBOL_HOST_CAP_PIXEL_PRESENT |
	BOBOL_HOST_CAP_PROGRESSIVE_PRESENT | BOBOL_HOST_CAP_READBACK |
	BOBOL_HOST_CAP_FRAMEBUFFER_PRESENT;
    desc.visible = 0;
    desc.title = "MGED headless";
    desc.vsync = BOBOL_HOST_VSYNC_AUTO;

    if (!bobol_display_endpoint_render_engine_set(endpoint,
	    BOBOL_RENDER_ENGINE_AUTO) ||
	!bobol_display_endpoint_host_open(endpoint, "headless", &desc) ||
	!bobol_display_endpoint_render_engine_set(endpoint,
	    BOBOL_RENDER_ENGINE_SW)) {
	bobol_display_endpoint_host_detach(endpoint);
	return 0;
    }
    return 1;
}

int
cmd_screengrab(ClientData clientData, Tcl_Interp *interpreter, int argc, const char *argv[])
{
    int ret;
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;

    if (s->gedp == GED_NULL)
	return TCL_OK;

    /* Attach an offscreen software endpoint if running headless, so the grab
     * has something to render + read back. */
    if (view_state && view_state->vs_gvp)
	(void)mged_headless_endpoint_ensure(s, view_state->vs_gvp);

    if (setjmp(jmp_env) == 0)
	(void)signal(SIGINT, sig3);  /* allow interrupts */
    else
	return TCL_OK;

    /* Force the scene to be rendered before reading pixels. */
    mged_display_repaint_request(s->mged_curr_display, MGED_REPAINT_DEVICE_SETTING);
    refresh(s);

    struct ged_view_context *active_view_ctx = ged_view_active_ctx(s->gedp);
    if (!active_view_ctx) {
	ged_view_active_ctx_set(s->gedp, view_state->vs_gvp);
	active_view_ctx = ged_view_active_ctx(s->gedp);
    }

    ret = (*ctp->ged_func)(s->gedp, argc, (const char **)argv);
    GED_OUTPUT;

    (void)signal(SIGINT, SIG_IGN);

    if (ret & GED_HELP || ret == BRLCAD_OK)
	return TCL_OK;

    return TCL_ERROR;
}


/**
 * Command for initializing the Tk window and defaults.
 *
 * Usage:  loadtk [displayname[.screennum]]
 */
int
cmd_tk(ClientData clientData, Tcl_Interp *interpreter, int argc, const char *argv[])
{
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;

    int status;

    if (argc < 1 || 2 < argc) {
	struct bu_vls vls = BU_VLS_INIT_ZERO;

	bu_vls_printf(&vls, "help loadtk");
	Tcl_Eval(interpreter, bu_vls_addr(&vls));
	bu_vls_free(&vls);
	return TCL_ERROR;
    }

    if (argc == 1)
	status = gui_setup(s, (char *)NULL);
    else
	status = gui_setup(s, argv[1]);

    return status;
}


/**
 * Routes output to the named Tcl command.  With no command argument, removes
 * MGED's bu_log hook.
 */
int
cmd_output_hook(ClientData clientData, Tcl_Interp *interpreter, int argc, const char *argv[])
{
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;

    struct bu_vls infocommand = BU_VLS_INIT_ZERO;
    int status;

    if (argc < 1 || 2 < argc) {
	struct bu_vls vls = BU_VLS_INIT_ZERO;

	bu_vls_printf(&vls, "helpdevel output_hook");
	Tcl_Eval(interpreter, bu_vls_addr(&vls));
	bu_vls_free(&vls);
	return TCL_ERROR;
    }

    if (argc < 2) {
	if (gui_output_hook_active) {
	    bu_log_delete_hook(gui_output, (void *)s);
	    gui_output_hook_active = 0;
	}
	return TCL_OK;
    }

    /* Make sure the command exists before putting in the hook! */
    /* Note - the parameters to proc could be wrong and/or the proc
     * could still disappear later.
     */
    bu_vls_strcat(&infocommand, "info commands ");
    bu_vls_strcat(&infocommand, argv[1]);
    status = Tcl_Eval(interpreter, bu_vls_addr(&infocommand));
    bu_vls_free(&infocommand);

    if (status != TCL_OK || Tcl_GetStringResult(interpreter)[0] == '\0') {
	Tcl_AppendResult(interpreter, "command does not exist", (char *)NULL);
	return TCL_ERROR;
    }

    /* Also, don't allow silly infinite loops. */

    if (BU_STR_EQUAL(argv[1], argv[0])) {
	Tcl_AppendResult(interpreter, "Detected potential infinite loop in cmd_output_hook.", (char *)NULL);
	return TCL_ERROR;
    }

    /* Update the callback name without removing a functioning hook. */
    bu_semaphore_acquire(MGED_SEM_LOG);
    bu_vls_sprintf(&tcl_output_cmd, "%s", argv[1]);
    bu_semaphore_release(MGED_SEM_LOG);

    if (!gui_output_hook_active) {
	bu_log_add_hook(gui_output, (void *)s);
	gui_output_hook_active = 1;
    }

    Tcl_ResetResult(interpreter);
    return TCL_OK;
}


int
cmd_nop(ClientData clientData, Tcl_Interp *interp, int argc, const char *argv[])
{
    (void)clientData;
    (void)interp;
    (void)argc;
    (void)argv;
    return TCL_OK;
}


int
cmd_cmd_win(ClientData clientData, Tcl_Interp *interpreter, int argc, const char *argv[])
{
    struct bu_vls vls = BU_VLS_INIT_ZERO;
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;

    if (argc < 2) {
	bu_vls_printf(&vls, "helpdevel cmd_win");
	Tcl_Eval(interpreter, bu_vls_addr(&vls));
	bu_vls_free(&vls);
	return TCL_ERROR;
    }

    if (BU_STR_EQUAL(argv[1], "open")) {
	struct cmd_list *clp;
	int name_not_used = 1;

	if (argc != 3) {
	    bu_vls_printf(&vls, "helpdevel cmd_win");
	    Tcl_Eval(interpreter, bu_vls_addr(&vls));
	    bu_vls_free(&vls);
	    return TCL_ERROR;
	}

	/* Search to see if there exists a command window with this name */
	for (BU_LIST_FOR (clp, cmd_list, &head_cmd_list.l))
	    if (BU_STR_EQUAL(argv[2], bu_vls_addr(&clp->cl_name))) {
		name_not_used = 0;
		break;
	    }

	if (name_not_used) {
	    clp = (struct cmd_list *)bu_malloc(sizeof(struct cmd_list), "cmd_list");
	    memset((void *)clp, 0, sizeof(struct cmd_list));
	    BU_LIST_APPEND(&head_cmd_list.l, &clp->l);
	    clp->cl_cur_hist = head_cmd_list.cl_cur_hist;
	    bu_vls_init(&clp->cl_more_default);
	    bu_vls_init(&clp->cl_name);
	    bu_vls_strcpy(&clp->cl_name, argv[2]);
	}

	bu_vls_free(&vls);
	return TCL_OK;
    }

    if (BU_STR_EQUAL(argv[1], "close")) {
	struct cmd_list *clp;

	if (argc != 3) {
	    bu_vls_printf(&vls, "helpdevel cmd_win");
	    Tcl_Eval(interpreter, bu_vls_addr(&vls));
	    bu_vls_free(&vls);
	    return TCL_ERROR;
	}

	/* First, search to see if there exists a command window with
	 * the name in argv[2].
	 */
	for (BU_LIST_FOR (clp, cmd_list, &head_cmd_list.l))
	    if (BU_STR_EQUAL(argv[2], bu_vls_addr(&clp->cl_name)))
		break;

	if (clp == &head_cmd_list) {
	    if (BU_STR_EQUAL(argv[2], "mged"))
		Tcl_AppendResult(interpreter, "cmd_close: not allowed to close \"mged\"",
				 (char *)NULL);
	    else
		Tcl_AppendResult(interpreter, "cmd_close: did not find \"", argv[2],
				 "\"", (char *)NULL);
	    return TCL_ERROR;
	}

	if (clp == curr_cmd_list)
	    curr_cmd_list = &head_cmd_list;

	BU_LIST_DEQUEUE(&clp->l);
	if (clp->cl_tie != NULL)
	    clp->cl_tie->display_tie = CMD_LIST_NULL;
	bu_vls_free(&clp->cl_more_default);
	bu_vls_free(&clp->cl_name);
	bu_free((void *)clp, "cmd_close: clp");

	bu_vls_free(&vls);
	return TCL_OK;
    }

    if (BU_STR_EQUAL(argv[1], "get")) {
	if (argc != 2) {
	    bu_vls_printf(&vls, "helpdevel cmd_win");
	    Tcl_Eval(interpreter, bu_vls_addr(&vls));
	    bu_vls_free(&vls);

	    return TCL_ERROR;
	}

	Tcl_AppendElement(interpreter, bu_vls_addr(&curr_cmd_list->cl_name));

	bu_vls_free(&vls);
	return TCL_OK;
    }

    if (BU_STR_EQUAL(argv[1], "set")) {
	if (argc != 3) {
	    bu_vls_printf(&vls, "helpdevel cmd_win");
	    Tcl_Eval(interpreter, bu_vls_addr(&vls));
	    bu_vls_free(&vls);
	    return TCL_ERROR;
	}

	for (BU_LIST_FOR (curr_cmd_list, cmd_list, &head_cmd_list.l)) {
	    if (!BU_STR_EQUAL(bu_vls_addr(&curr_cmd_list->cl_name), argv[2]))
		continue;

	    break;
	}

	if (curr_cmd_list->cl_tie) {
	    mged_current_display_set(s, curr_cmd_list->cl_tie);

	    if (s->gedp != GED_NULL)
		ged_view_active_ctx_set(s->gedp, view_state->vs_gvp);
	}

	bu_vls_trunc(&curr_cmd_list->cl_more_default, 0);
	bu_vls_free(&vls);
	return TCL_OK;
    }

    bu_vls_printf(&vls, "helpdevel cmd_win");
    Tcl_Eval(interpreter, bu_vls_addr(&vls));
    bu_vls_free(&vls);

    return TCL_ERROR;
}


int
cmd_get_more_default(ClientData UNUSED(clientData), Tcl_Interp *interpreter, int argc, const char *argv[])
{
    if (argc != 1) {
	struct bu_vls vls = BU_VLS_INIT_ZERO;

	bu_log("Unrecognized option [%s]\n", argv[1]);

	bu_vls_printf(&vls, "helpdevel get_more_default");
	Tcl_Eval(interpreter, bu_vls_addr(&vls));
	bu_vls_free(&vls);
	return TCL_ERROR;
    }

    Tcl_AppendResult(interpreter, bu_vls_addr(&curr_cmd_list->cl_more_default), (char *)NULL);
    return TCL_OK;
}


int
cmd_set_more_default(ClientData UNUSED(clientData), Tcl_Interp *interpreter, int argc, const char *argv[])
{
    if (argc != 2) {
	struct bu_vls vls = BU_VLS_INIT_ZERO;

	bu_vls_printf(&vls, "helpdevel set_more_default");
	Tcl_Eval(interpreter, bu_vls_addr(&vls));
	bu_vls_free(&vls);
	return TCL_ERROR;
    }

    bu_vls_strcpy(&curr_cmd_list->cl_more_default, argv[1]);
    return TCL_OK;
}


/**
 * This routine is called to process a vls full of commands.  Each
 * command is newline terminated.  The input string will not be
 * altered in any way.
 *
 * Returns -
 * !0 when a prompt needs to be printed.
 * 0 no prompt needed.
 */
int
cmdline(struct mged_state *s, struct bu_vls *vp, int record)
{
    struct bu_vls globbed = BU_VLS_INIT_ZERO;
    struct bu_vls tmp_vls = BU_VLS_INIT_ZERO;
    struct bu_vls save_vp = BU_VLS_INIT_ZERO;
    size_t len;
    const char *cp;

    BU_CK_VLS(vp);

    if (mged_shutting_down(s))
	return CMD_OK;

    if (bu_vls_strlen(vp) <= 0)
	return CMD_OK;

    bu_vls_vlscat(&save_vp, vp);

    /* MUST MAKE A BACKUP OF THE INPUT STRING AND USE THAT IN THE CALL
       TO Tcl_Eval!!!

       You never know who might change the string (append to it...)
       (f_mouse is notorious for adding things to the input string) If
       it were to change while it was still being evaluated, Horrible
       Things could happen.
    */

    if (glob_compat_mode) {
	struct bu_vls tmpstr = BU_VLS_INIT_ZERO;
	if (s->gedp == GED_NULL)
	    return CMD_BAD;

	/* Cache the state bits we might change in s->gedp */
	bu_vls_sprintf(&tmpstr, "%s", bu_vls_addr(s->gedp->ged_result_str));

	/* Run ged_glob */
	const char *av[2] = {"glob", NULL};
	av[1] = bu_vls_cstr(vp);
	(void)ged_exec_glob(s->gedp, 2, av);
	if (bu_vls_strlen(s->gedp->ged_result_str) > 0) {
	    bu_vls_sprintf(&globbed, "%s", bu_vls_addr(s->gedp->ged_result_str));
	} else {
	    bu_vls_vlscat(&globbed, vp);
	}

	/* put s->gedp back where it was */
	bu_vls_sprintf(s->gedp->ged_result_str, "%s", bu_vls_addr(&tmpstr));

	/* cleanup */
	bu_vls_free(&tmpstr);
    } else {
	bu_vls_vlscat(&globbed, vp);
    }

    int64_t start = bu_gettime();
    int status = Tcl_Eval(s->interp, bu_vls_addr(&globbed));
    int64_t finish = bu_gettime();
    const char *result = Tcl_GetStringResult(s->interp);

    /* Contemplate the result reported by the Tcl interpreter. */

    switch (status) {
	case TCL_RETURN:
	case TCL_OK:
	    if (setjmp(jmp_env) == 0) {
		len = strlen(result);

		/* If the command had something to say, print it out. */
		if (len > 0) {
		    (void)signal(SIGINT, sig3);  /* allow interrupts */

		    bu_log("%s%s", result,
			   result[len-1] == '\n' ? "" : "\n");

		    (void)signal(SIGINT, SIG_IGN);
		}

		/* A user typed this command so let everybody see,
		 * then record it in the history.
		 */
		if (record && tkwin != NULL) {
		    bu_vls_printf(&tmp_vls, "distribute_text {} {%s} {%s}",
				  bu_vls_addr(&save_vp), result);
		    Tcl_Eval(s->interp, bu_vls_addr(&tmp_vls));
		    Tcl_ResetResult(s->interp);
		}

		if (record)
		    history_record(&save_vp, start, finish, CMD_OK);

	    } else {
		/* XXXXXX */
		bu_semaphore_release(BU_SEM_SYSCALL);
		bu_log("\n");
	    }

	    bu_vls_strcpy(&s->mged_prompt, MGED_PROMPT);
	    status = CMD_OK;
	    goto end;

	case TCL_ERROR:
	default:

	    /* First check to see if it's a secret message. */

	    if ((cp = strstr(result, MORE_ARGS_STR)) != NULL) {
		bu_vls_trunc(&s->mged_prompt, 0);

		if (cp == result) {
		    bu_vls_printf(&s->mged_prompt, "\r%s",
				  result+sizeof(MORE_ARGS_STR)-1);
		} else {
		    struct bu_vls buf = BU_VLS_INIT_ZERO;

		    len = cp - result;
		    bu_vls_strncpy(&buf, result, len);
		    bu_log("%s%s", bu_vls_addr(&buf), result[len-1] == '\n' ? "" : "\n");
		    bu_vls_free(&buf);

		    bu_vls_printf(&s->mged_prompt, "\r%s",
				  result+sizeof(MORE_ARGS_STR)-1+len);
		}

		status = CMD_MORE;
		goto end;
	    }

	    /* Otherwise, it's just a regular old error. */

	    len = strlen(result);
	    if (len > 0) bu_log("%s%s", result,
				result[len-1] == '\n' ? "" : "\n");

	    if (record)
		history_record(&save_vp, start, finish, CMD_BAD);

	    bu_vls_strcpy(&s->mged_prompt, MGED_PROMPT);
	    status = CMD_BAD;

	    /* Fall through to end */
    }

end:
    if (s->gedp && (ged_db_change_update(s->gedp) & GED_DB_CHANGE_EFFECT_ERROR))
	bu_log("Database reconciliation failed; changes remain pending.\n");
    bu_vls_free(&globbed);
    bu_vls_free(&tmp_vls);
    bu_vls_free(&save_vp);

    return status;
}


int
mged_print_result(int UNUSED(ac), const char **UNUSED(av), void *d, void *UNUSED(ud))
{
    struct mged_state *s = (struct mged_state *)d;
    size_t len;
    const char *result = Tcl_GetStringResult(s->interp);

    len = strlen(result);
    if (len > 0) {
	bu_log("%s%s", result,
	       result[len-1] == '\n' ? "" : "\n");

	pr_prompt(s);
    }

    Tcl_ResetResult(s->interp);

    return TCL_OK;
}


int
mged_print_str(int UNUSED(ac), const char **UNUSED(av), void *d, void *UNUSED(ud))
{
    struct mged_state *s = (struct mged_state *)d;

    Tcl_AppendResult(s->interp, bu_vls_cstr(MEDIT(s)->log_str), (char *)NULL);

    return TCL_OK;
}

int
mged_view_update(int UNUSED(ac), const char **UNUSED(av), void *d, void *UNUSED(ud))
{
    struct mged_state *s = (struct mged_state *)d;

    mged_refresh_request_current(s, GED_VIEW_REFRESH_VIEW);
    (void)Tcl_Eval(s->interp, "active_edit_callback");

    return TCL_OK;
}

int
mged_view_set_flag(int UNUSED(ac), const char **UNUSED(av), void *d, void *flagp)
{
    struct mged_state *s = (struct mged_state *)d;
    int *flag = (int *)flagp;

    if (flag && *flag)
	mged_refresh_request_current(s, GED_VIEW_REFRESH_VIEW);

    return TCL_OK;
}

int
mged_get_filename(int ac, const char **av, void *d, void *sret)
{
    if (!ac || !av || !d || !sret)
	return BRLCAD_ERROR;

    char *str = bu_strdup(av[0]);
    char **ret = (char **)sret;

    struct mged_state *s = (struct mged_state *)d;
    struct bu_vls cmd = BU_VLS_INIT_ZERO;
    struct bu_vls varname_vls = BU_VLS_INIT_ZERO;
    char *dir;
    char *fptr;
    char *ptr1;
    char *ptr2;

    bu_vls_strcpy(&varname_vls, "mged_gui(getFileDir)");

    if ((fptr=strrchr(str, '/'))) {
	dir = (char *)bu_malloc((strlen(str)+1)*sizeof(char), "get_file_name: dir");
	ptr1 = str;
	ptr2 = dir;
	while (ptr1 != fptr)
	    *ptr2++ = *ptr1++;
	*ptr2 = '\0';
	Tcl_SetVar(s->interp, bu_vls_addr(&varname_vls), dir, TCL_GLOBAL_ONLY);
	bu_free((void *)dir, "get_file_name: directory string");
    }

    if (mged_display_pathname(s->mged_curr_display)) {
	bu_vls_printf(&cmd,
		"getFile %s %s {{{All Files} {*}}} {Get File}",
		mged_display_pathname(s->mged_curr_display),
		bu_vls_addr(&varname_vls));
    }
    bu_vls_free(&varname_vls);

    if (Tcl_Eval(s->interp, bu_vls_addr(&cmd))) {
	(*ret) = NULL;
	goto str_ret;
    }
    if (Tcl_GetStringResult(s->interp)[0] != '\0') {
	(*ret) = bu_strdup(Tcl_GetStringResult(s->interp));
	goto str_ret;
    }
str_ret:
    bu_vls_free(&cmd);
    bu_free(str, "str");
    return BRLCAD_OK;
}

/**
 * Let the user temporarily escape from the editor Format: %
 */
int
f_comm(ClientData clientData, Tcl_Interp *interpreter, int argc, const char *argv[])
{
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;

    if (argc != 1 || s->startup.ui != MGED_UI_CLASSIC || curr_cmd_list != &head_cmd_list) {
	struct bu_vls vls = BU_VLS_INIT_ZERO;

	bu_vls_printf(&vls, "help %s", argv[0]);
	Tcl_Eval(interpreter, bu_vls_addr(&vls));
	bu_vls_free(&vls);
	return TCL_ERROR;
    }

#ifndef _WIN32
    {
	int pid, rpid;
	int retcode;

	(void)signal(SIGINT, SIG_IGN);
	if ((pid = fork()) == 0) {
	    (void)signal(SIGINT, SIG_DFL);
	    (void)execl("/bin/sh", "-", (char *)NULL);
	    perror("/bin/sh");
	    mged_finish(s, 11);
	}

	while ((rpid = wait(&retcode)) != pid && rpid != -1)
	    ;
    }
#endif

    Tcl_AppendResult(s->interp, "Returning to MGED\n", (char *)NULL);

    return TCL_OK;
}


/**
 * Quit and exit gracefully. Format: q
 */
int
f_quit(ClientData clientData, Tcl_Interp *interpreter, int argc, const char *argv[])
{
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;

    if (argc < 1 || 1 < argc) {
	struct bu_vls vls = BU_VLS_INIT_ZERO;

	bu_vls_printf(&vls, "help %s", argv[0]);
	Tcl_Eval(interpreter, bu_vls_addr(&vls));
	bu_vls_free(&vls);
	return TCL_ERROR;
    }

    if (s->global_editing_state != ST_VIEW)
	button(s, BE_REJECT);

    quit(s);			/* Exiting time */
    /* NOTREACHED */
    return TCL_OK;
}


/**
 * SYNOPSIS
 * tie [cw [view]]
 * tie -u cw
 *
 * DESCRIPTION
 * This command ties/associates a command window (cw) to a graphics
 * view. When a command window is tied to a graphics view, all commands
 * issued from this window will be
 * directed at a particular graphics view. Otherwise, the commands
 * issued will be directed at the current graphics window.
 *
 * EXAMPLES
 * tie ---> returns a list of command-window/graphics-view associations
 * tie cw1 ---> returns the graphics view, if it exists, associated with cw1
 * tie cw1 view1 ---> associates cw1 with view1
 * tie -u cw1 ---> removes the association, if it exists, cw1 has with a graphics view
 */
int
f_tie(ClientData UNUSED(clientData), Tcl_Interp *interpreter, int argc, const char *argv[])
{
    int uflag = 0;		/* untie flag */
    struct cmd_list *clp;
    struct mged_display *dlp = MGED_DISPLAY_NULL;
    struct bu_vls vls = BU_VLS_INIT_ZERO;

    if (argc < 1 || 3 < argc) {
	bu_vls_printf(&vls, "helpdevel tie");
	Tcl_Eval(interpreter, bu_vls_addr(&vls));
	bu_vls_free(&vls);
	return TCL_ERROR;
    }

    if (argc == 1) {
	for (BU_LIST_FOR (clp, cmd_list, &head_cmd_list.l)) {
	    bu_vls_trunc(&vls, 0);
	    if (clp->cl_tie) {
		struct bu_vls *pn = mged_display_pathname_vls(clp->cl_tie);
		if (pn && bu_vls_strlen(pn)) {
		    bu_vls_printf(&vls, "%s %s", bu_vls_cstr(&clp->cl_name), bu_vls_cstr(pn));
		    Tcl_AppendElement(interpreter, bu_vls_cstr(&vls));
		}
	    } else {
		bu_vls_printf(&vls, "%s {}", bu_vls_cstr(&clp->cl_name));
		Tcl_AppendElement(interpreter, bu_vls_cstr(&vls));
	    }
	}

	bu_vls_trunc(&vls, 0);
	if (clp->cl_tie) {
	    struct bu_vls *pn = mged_display_pathname_vls(clp->cl_tie);
	    if (pn && bu_vls_strlen(pn)) {
		bu_vls_printf(&vls, "%s %s", bu_vls_cstr(&clp->cl_name), bu_vls_cstr(pn));
		Tcl_AppendElement(interpreter, bu_vls_cstr(&vls));
	    }
	} else {
	    bu_vls_printf(&vls, "%s {}", bu_vls_cstr(&clp->cl_name));
	    Tcl_AppendElement(interpreter, bu_vls_cstr(&vls));
	}

	bu_vls_free(&vls);
	return TCL_OK;
    }

    if (argv[1][0] == '-' && argv[1][1] == 'u') {
	uflag = 1;
	--argc;
	++argv;
    }

    if (argc < 2) {
	bu_vls_printf(&vls, "help tie");
	Tcl_Eval(interpreter, bu_vls_addr(&vls));
	bu_vls_free(&vls);
	return TCL_ERROR;
    }

    for (BU_LIST_FOR (clp, cmd_list, &head_cmd_list.l))
	if (BU_STR_EQUAL(bu_vls_addr(&clp->cl_name), argv[1]))
	    break;

    if (clp == &head_cmd_list &&
	(!BU_STR_EQUAL(bu_vls_addr(&head_cmd_list.cl_name), argv[1]))) {
	Tcl_AppendResult(interpreter, "f_tie: unrecognized command_window - ", argv[1],
			 "\n", (char *)NULL);
	bu_vls_free(&vls);
	return TCL_ERROR;
    }

    if (uflag) {
	if (clp->cl_tie)
	    clp->cl_tie->display_tie = (struct cmd_list *)NULL;

	clp->cl_tie = (struct mged_display *)NULL;

	bu_vls_free(&vls);
	return TCL_OK;
    }

    /* Print the graphics view associated with this command window. */
    if (argc == 2) {
	if (clp->cl_tie) {
	    struct bu_vls *pn = mged_display_pathname_vls(clp->cl_tie);
	    if (pn && bu_vls_strlen(pn)) {
		Tcl_AppendElement(interpreter, bu_vls_cstr(pn));
	    }
	} else {
	    Tcl_AppendElement(interpreter, "");
	}
	bu_vls_free(&vls);
	return TCL_OK;
    }

    if (*argv[2] != '.')
	bu_vls_printf(&vls, ".%s", argv[2]);
    else
	bu_vls_strcpy(&vls, argv[2]);

    for (size_t di = 0; di < BU_PTBL_LEN(&active_display_set); di++) {
	struct mged_display *m_dmp = (struct mged_display *)BU_PTBL_GET(&active_display_set, di);
	struct bu_vls *pn = mged_display_pathname_vls(m_dmp);
	if (pn && !bu_vls_strcmp(&vls, pn)) {
	    dlp = m_dmp;
	    break;
	}
    }

    if (dlp == MGED_DISPLAY_NULL) {
	Tcl_AppendResult(interpreter, "f_tie: unrecognized path name - ",
			 bu_vls_addr(&vls), "\n", (char *)NULL);
	bu_vls_free(&vls);
	return TCL_ERROR;
    }

    /* already tied */
    if (clp->cl_tie)
	clp->cl_tie->display_tie = (struct cmd_list *)NULL;

    clp->cl_tie = dlp;

    /* already tied */
    if (dlp->display_tie)
	dlp->display_tie->cl_tie = (struct mged_display *)NULL;

    dlp->display_tie = clp;

    bu_vls_free(&vls);
    return TCL_OK;
}


int
f_postscript(ClientData clientData, Tcl_Interp *interpreter, int argc, const char *argv[])
{
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;
    if (argc < 2) {
	struct bu_vls vls = BU_VLS_INIT_ZERO;

	bu_vls_printf(&vls, "help postscript");
	Tcl_Eval(interpreter, bu_vls_addr(&vls));
	bu_vls_free(&vls);
	return TCL_ERROR;
    }

    if (s->gedp == GED_NULL)
	return TCL_OK;

    ged_view_active_ctx_set(s->gedp, view_state->vs_gvp);

    /* The historical MGED command uses -c for creator, while the GED
     * exporter uses -a so -c remains available for border color. */
    char **ged_argv = bu_argv_dup((size_t)argc, argv);
    for (int i = 1; i < argc; i++) {
	if (ged_argv[i][0] == '-' && ged_argv[i][1] == 'c')
	    ged_argv[i][1] = 'a';
    }

    int status = ged_exec(s->gedp, argc, (const char **)ged_argv);
    bu_argv_free((size_t)argc, ged_argv);
    GED_OUTPUT;

    return (status == BRLCAD_OK || (status & GED_HELP)) ? TCL_OK : TCL_ERROR;
}


int
f_winset(ClientData clientData, Tcl_Interp *interpreter, int argc, const char *argv[])
{
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;

    if (argc < 1 || 2 < argc) {
	struct bu_vls vls = BU_VLS_INIT_ZERO;

	bu_vls_printf(&vls, "helpdevel winset");
	Tcl_Eval(interpreter, bu_vls_addr(&vls));
	bu_vls_free(&vls);
	return TCL_ERROR;
    }

    /* print pathname of drawing window with primary focus */
    if (argc == 1) {
	struct bu_vls *pn = mged_display_pathname_vls(s->mged_curr_display);
	if (pn && bu_vls_strlen(pn)) {
	    Tcl_AppendResult(interpreter, bu_vls_cstr(pn), (char *)NULL);
	}
	return TCL_OK;
    }

    /* change primary focus to window argv[1] */
    for (size_t di = 0; di < BU_PTBL_LEN(&active_display_set); di++) {
	struct mged_display *p = (struct mged_display *)BU_PTBL_GET(&active_display_set, di);
	struct bu_vls *pn = mged_display_pathname_vls(p);
	if (pn && BU_STR_EQUAL(argv[1], bu_vls_cstr(pn))) {
	    mged_current_display_set(s, p);

	    if (s->mged_curr_display->display_tie)
		curr_cmd_list = s->mged_curr_display->display_tie;
	    else
		curr_cmd_list = &head_cmd_list;

	    if (s->gedp != GED_NULL)
		ged_view_active_ctx_set(s->gedp, view_state->vs_gvp);

	    return TCL_OK;
	}
    }

    Tcl_AppendResult(interpreter, "Unrecognized pathname - ", argv[1],
		     "\n", (char *)NULL);
    return TCL_ERROR;
}


void
mged_global_variable_setup(struct mged_state *s)
{
    Tcl_LinkVar(s->interp, "mged_default(db_warn)", (char *)&mged_global_db_ctx.db_warn, TCL_LINK_INT);
    Tcl_LinkVar(s->interp, "mged_default(db_upgrade)", (char *)&mged_global_db_ctx.db_upgrade, TCL_LINK_INT);
    Tcl_LinkVar(s->interp, "mged_default(db_version)", (char *)&mged_global_db_ctx.db_version, TCL_LINK_INT);

    Tcl_LinkVar(s->interp, "edit_class", (char *)&s->s_edit->es_edclass, TCL_LINK_INT);
    Tcl_LinkVar(s->interp, "edit_solid_flag", (char *)&MEDIT(s)->edit_flag, TCL_LINK_INT);
    Tcl_LinkVar(s->interp, "edit_object_flag", (char *)&edobj, TCL_LINK_INT);

    /* link some tcl variables to these corresponding globals */
    Tcl_LinkVar(s->interp, "glob_compat_mode", (char *)&glob_compat_mode, TCL_LINK_BOOLEAN);
    Tcl_LinkVar(s->interp, "output_as_return", (char *)&output_as_return, TCL_LINK_BOOLEAN);
}


void
mged_global_variable_teardown(struct mged_state *s)
{
    Tcl_UnlinkVar(s->interp, "mged_default(db_warn)");
    Tcl_UnlinkVar(s->interp, "mged_default(db_upgrade)");
    Tcl_UnlinkVar(s->interp, "mged_default(db_version)");

    Tcl_UnlinkVar(s->interp, "edit_class");
    Tcl_UnlinkVar(s->interp, "edit_solid_flag");
    Tcl_UnlinkVar(s->interp, "edit_object_flag");

    Tcl_UnlinkVar(s->interp, "glob_compat_mode");
    Tcl_UnlinkVar(s->interp, "output_as_return");
}


int
f_bomb(ClientData UNUSED(clientData), Tcl_Interp *UNUSED(interpreter), int argc, const char *argv[])
{
    char buffer[1024] = {0};
    struct bu_vls vls = BU_VLS_INIT_ZERO;

    if (argc > 1) {
	argc--; argv++;

	bu_vls_from_argv(&vls, argc, argv);
	snprintf(buffer, 1024, "%s", bu_vls_addr(&vls));
	bu_vls_free(&vls);
    }

    bu_exit(EXIT_FAILURE, "%s", buffer);

    /* This is never reached */

    return TCL_OK;
}


/**
 *@brief
 * Called when the named proc created by rt_gettrees() is destroyed.
 */
static void
wdb_deleteProc_rt(void *clientData)
{
    struct application *ap = (struct application *)clientData;
    struct rt_i *rtip;

    RT_AP_CHECK(ap);
    rtip = ap->a_rt_i;
    RT_CK_RTI(rtip);

    rt_i_destroy(rtip);
    ap->a_rt_i = (struct rt_i *)NULL;

    bu_free((void *)ap, "struct application");
}


int
cmd_rt_gettrees(ClientData clientData, Tcl_Interp *UNUSED(interpreter), int argc, const char *argv[])
{
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;

    struct rt_i *rtip;
    struct application *ap;
    struct resource *resp;
    const char *newprocname;

    CHECK_DBI_NULL;
    RT_CK_WDB(s->wdbp);
    RT_CK_DBI(s->wdbp->dbip);

    if (argc < 3) {
        struct bu_vls vls;

        bu_vls_init(&vls);
        bu_vls_printf(&vls, "helplib_alias wdb_rt_gettrees %s", argv[0]);
        Tcl_Eval((Tcl_Interp *)s->wdbp->wdb_interp, bu_vls_addr(&vls));
        bu_vls_free(&vls);
        return TCL_ERROR;
    }

    rtip = rt_i_create(s->wdbp->dbip);
    newprocname = argv[1];

    /* Delete previous proc (if any) to release all that memory, first */
    (void)Tcl_DeleteCommand((Tcl_Interp *)s->wdbp->wdb_interp, newprocname);

    while (argc > 2 && argv[2][0] == '-') {
        if (BU_STR_EQUAL(argv[2], "-i")) {
            rtip->rti_dont_instance = 1;
            argc--;
            argv++;
            continue;
        }
        if (BU_STR_EQUAL(argv[2], "-u")) {
            rtip->useair = 1;
            argc--;
            argv++;
            continue;
        }
        break;
    }

    if (argc-2 < 1) {
        Tcl_AppendResult((Tcl_Interp *)s->wdbp->wdb_interp,
                         "rt_gettrees(): no geometry has been specified ", (char *)NULL);
        return TCL_ERROR;
    }

    if (rt_gettrees(rtip, argc-2, (const char **)&argv[2], 1) < 0) {
        Tcl_AppendResult((Tcl_Interp *)s->wdbp->wdb_interp,
                         "rt_gettrees() returned error", (char *)NULL);
        rt_i_destroy(rtip);
        return TCL_ERROR;
    }

    /* Establish defaults for this rt_i */
    rtip->rti_hasty_prep = 1;   /* Tcl isn't going to fire many rays */

    /*
     * In case of multiple instances of the library, make sure that
     * each instance has a separate resource structure,
     * because the bit vector lengths depend on # of solids.
     * And the "overwrite" sequence in Tcl is to create the new
     * proc before running the Tcl_CmdDeleteProc on the old one,
     * which in this case would trash rt_uniresource. (TODO - is this still true?)
     * Once on the rti_resources list, rt_clean() will clean 'em up.
     */
    BU_ALLOC(resp, struct resource);
    rt_init_resource(resp, 0, rtip);
    BU_ASSERT(BU_PTBL_GET(&rtip->rti_resources, 0) != NULL);

    BU_ALLOC(ap, struct application);
    RT_APPLICATION_INIT(ap);
    ap->a_magic = RT_AP_MAGIC;
    ap->a_resource = resp;
    ap->a_rt_i = rtip;
    ap->a_purpose = "Conquest!";

    rt_ck(rtip);

    /* Instantiate the proc, with clientData of wdb */
    /* Beware, returns a "token", not TCL_OK. */
    (void)Tcl_CreateCommand((Tcl_Interp *)s->wdbp->wdb_interp, newprocname, tclcad_rt,
                            (ClientData)ap, wdb_deleteProc_rt);

    /* Return new function name as result */
    Tcl_AppendResult((Tcl_Interp *)s->wdbp->wdb_interp, newprocname, (char *)NULL);

    return TCL_OK;

}


int
cmd_nmg_collapse(ClientData clientData, Tcl_Interp *interpreter, int argc, const char *argv[])
{
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;

    const char *av[3];
    int ret;

    if (s->gedp == GED_NULL)
	return TCL_OK;

    ret = run_ged_async(s, [&]() -> int { return ged_exec(s->gedp, argc, (const char **)argv); });
    GED_OUTPUT;

    if (ret)
	return TCL_ERROR;

    av[0] = "e";
    av[1] = argv[2];
    av[2] = NULL;

    return cmd_draw(clientData, interpreter, 2, av);
}


/**
 * Change the local units of the description.  Base unit is fixed in
 * mm, so this just changes the current local unit that the user works
 * in.
 */
int
cmd_units(ClientData clientData, Tcl_Interp *interpreter, int argc, const char *argv[])
{
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;

    int ret;
    fastf_t sf;

    if (s->gedp == GED_NULL)
	return TCL_OK;

    if (s->dbip == DBI_NULL) {
	bu_log("Cannot run 'units' without a database open.\n");
	return TCL_ERROR;
    }

    sf = s->dbip->dbi_base2local;
    ret = run_ged_async(s, [&]() -> int { return ged_exec(s->gedp, argc, (const char **)argv); });
    GED_OUTPUT;

    if (ret)
	return TCL_ERROR;

    set_localunit_TclVar(s);
    sf = s->dbip->dbi_base2local / sf;
    update_grids(s,sf);
    mged_refresh_request_all(s, GED_VIEW_REFRESH_ALL);
    mged_display_repaint_request(s->mged_curr_display, MGED_REPAINT_INTERACTION);

    return TCL_OK;
}


/**
 * Search command in the style of the Unix find command for db
 * objects.
 */
int
cmd_search(ClientData clientData, Tcl_Interp *interpreter, int argc, const char *argv[])
{
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;

    int ret;

    if (s->gedp == GED_NULL)
	return TCL_OK;

    if (_search_may_exec(argc, argv) && _capture_search_snapshot(s) != TCL_OK)
	bu_log("search interp: failed to capture the main Tcl interpreter state\n");

    ret = run_ged_async(s, [&]() -> int {
	return ged_exec(s->gedp, argc, (const char **)argv);
    }, command_interrupt_mode::cooperative);
    _clear_search_snapshot(s);
    GED_OUTPUT;

    if (ret)
	return TCL_ERROR;

    return TCL_OK;

}

/**
 * "tol" displays current settings
 * "tol abs #" sets absolute tolerance.  # > 0.0
 * "tol rel #" sets relative tolerance.  0.0 < # < 1.0
 * "tol norm #" sets normal tolerance, in degrees.
 * "tol dist #" sets calculational distance tolerance
 * "tol perp #" sets calculational normal tolerance.
 */
int
cmd_tol(ClientData clientData, Tcl_Interp *interpreter, int argc, const char *argv[])
{
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;

    int ret;

    if (s->gedp == GED_NULL)
	return TCL_OK;

    ret = run_ged_async(s, [&]() -> int { return ged_exec(s->gedp, argc, (const char **)argv); });
    GED_OUTPUT;

    if (ret)
	return TCL_ERROR;

    s->tol.tol = s->wdbp->wdb_tol;
    s->tol.ttol = s->wdbp->wdb_ttol;

    /* hack to keep mged tolerance settings current */
    s->tol.abs_tol = s->tol.ttol.abs;
    s->tol.rel_tol = s->tol.ttol.rel;
    s->tol.nrm_tol = s->tol.ttol.norm;

    return TCL_OK;
}


/* defined in chgview.c */
extern "C" int edit_com(struct mged_state *s, int argc, const char *argv[]);

/**
 * Run ged_blast, then update the views
 * Format: B object
 */
int
cmd_blast(ClientData clientData, Tcl_Interp *UNUSED(interpreter), int argc, const char *argv[])
{
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;

    int ret;

    if (s->gedp == GED_NULL)
	return TCL_OK;

    ret = mged_ged_draw_async(s, argc, argv);
    if (ret)
	return TCL_ERROR;

    mged_refresh_request_all(s, GED_VIEW_REFRESH_ALL);
    mged_display_repaint_request(s->mged_curr_display,
	MGED_REPAINT_INTERACTION);
    if (mged_variables && mged_variables->mv_autosize)
	mged_draw_autoview_state_sync(s);

    return TCL_OK;
}


/**
 * Edit something (add to visible display).  Format: e object
 */
int
cmd_draw(ClientData clientData, Tcl_Interp *UNUSED(interpreter), int argc, const char *argv[])
{
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;

    return edit_com(s, argc, argv);
}


/**
 * Format: ev objects
 */
int
cmd_ev(ClientData clientData,
       Tcl_Interp *UNUSED(interpreter),
       int argc,
       const char *argv[])
{
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;
    return edit_com(s, argc, argv);
}


/**
 * The "Big E" command.  Evaluated Edit something (add to visible
 * display).  Usage: E object(s)
 */
int
cmd_E(ClientData clientData,
      Tcl_Interp *UNUSED(interpreter),
      int argc,
      const char *argv[])
{
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;
    return edit_com(s, argc, argv);
}


int
cmd_shaded_mode(ClientData clientData,
		Tcl_Interp *interpreter,
		int argc,
		const char *argv[])
{
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;

    int ret;

    /* check to see if we have -a or -auto */
    if (argc == 3 &&
	strlen(argv[1]) >= 2 &&
	argv[1][0] == '-' &&
	argv[1][1] == 'a') {
	struct bu_vls vls = BU_VLS_INIT_ZERO;

	/* set zbuffer, zclip and lighting for all */
	bu_vls_printf(&vls, "mged_shaded_mode_helper %s", argv[2]);
	Tcl_Eval(interpreter, bu_vls_addr(&vls));
	bu_vls_free(&vls);

	/* Remove -a while retaining the command name at argv[0]. */
	argv[1] = argv[2];
	--argc;
    }

    ret = run_ged_async(s, [&]() -> int { return ged_exec(s->gedp, argc, (const char **)argv); });
    GED_OUTPUT;

    if (ret)
	return TCL_ERROR;

    return TCL_OK;
}


int
cmd_has_embedded_fb(ClientData UNUSED(clientData), Tcl_Interp *interpreter, int UNUSED(argc), const char **UNUSED(argv))
{
#ifdef USE_FBSERV
    Tcl_AppendResult(interpreter, "1", NULL);
#else
    Tcl_AppendResult(interpreter, "0", NULL);
#endif

    return TCL_OK;
}


int
cmd_ps(ClientData clientData,
       Tcl_Interp *interpreter,
       int UNUSED(argc),
       const char **UNUSED(argv))
{
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;

    int ret = 0;
    const char *av[2] = {"process", "list"};
    ret = run_ged_async(s, [&]() -> int { return ged_exec(s->gedp, 2, (const char **)av); });
    /* For the next couple releases, print a rename notice */
    mged_pr_output(interpreter);
    Tcl_AppendResult(interpreter, "(Note: former 'ps' command has been renamed to 'postscript')\n", NULL);
    Tcl_AppendResult(interpreter, bu_vls_addr(s->gedp->ged_result_str), NULL);
    return (ret) ? TCL_ERROR : TCL_OK;
}


int
cmd_stub(ClientData clientData, Tcl_Interp *UNUSED(interpreter), int argc, const char *argv[])
{
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;

    CHECK_DBI_NULL;

    if (argc != 1) {
        struct bu_vls vls;
        bu_vls_init(&vls);
        bu_vls_printf(&vls, "helplib_alias wdb_%s %s", argv[0], argv[0]);
        Tcl_Eval((Tcl_Interp *)s->wdbp->wdb_interp, bu_vls_addr(&vls));
        bu_vls_free(&vls);
        return TCL_ERROR;
    }

    Tcl_AppendResult((Tcl_Interp *)s->wdbp->wdb_interp, "%s: no database is currently opened!", argv[0], (char *)NULL);
    return TCL_ERROR;
}

/**
 * Stuff a string to stdout while leaving the current command-line
 * alone
 */
int
cmd_stuff_str(ClientData clientData, Tcl_Interp *interpreter, int argc, const char *argv[])
{
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;

    size_t i;

    if (argc != 2) {
	struct bu_vls vls = BU_VLS_INIT_ZERO;

	bu_vls_printf(&vls, "helpdevel stuff_str");
	Tcl_Eval(interpreter, bu_vls_addr(&vls));
	bu_vls_free(&vls);
	return TCL_ERROR;
    }

    if (s->startup.ui == MGED_UI_CLASSIC) {
	bu_log("\r%s\n", argv[1]);
	pr_prompt(s);
	bu_log("%s", bu_vls_addr(&s->input_str));
	pr_prompt(s);
	for (i = 0; i < s->input_str_index; ++i)
	    bu_log("%c", bu_vls_addr(&s->input_str)[i]);
    }

    return TCL_OK;
}

/* ----------------- view command ------------------ */
/* MGED maintains information in its view_state, but
 * libged commands operate on the ged_gvp - we need
 * to do some syncing if the view knob command changes
 * things in the ged view.  We also don't want to do
 * the typical full mged_svbase if view knob is used.
 */
static int
_view_is_knob(int argc, const char * const *argv)
{
    return (argc >= 2 && BU_STR_EQUAL(argv[1], "knob")) ? 1 : 0;
}

static int
_view_is_baseline_reset(int argc, const char * const *argv)
{
    if (argc < 2) return 0;
    if (BU_STR_EQUAL(argv[1], "autoview")) return 1;
    if (BU_STR_EQUAL(argv[1], "svbase")   ||
	BU_STR_EQUAL(argv[1], "svb")) return 1;
    return 0;
}

/* ----------------- Snapshot Support ------------------ */
/* We snapshot only the fields we overwrite/stage.
 * If future subcommands mutate additional fields (clipping,
 * animation settings, etc.) extend these sets.
 */

struct _view_cache {
    int   valid;

    /* Scalars */
    fastf_t scale;
    fastf_t initial_scale;
    fastf_t absolute_scale;
    fastf_t size;
    fastf_t inverse_size;
    fastf_t perspective;
    fastf_t local2base;
    fastf_t base2local;
    char    coord;
    char    rotate_about;

    /* Vectors */
    vect_t eye_pos;
    vect_t keypoint;
    vect_t aet;

    /* Matrices */
    mat_t rotation;
    mat_t center;
    mat_t model2view;
    mat_t view2model;
    mat_t pmodel2view;
    mat_t pmat;

    /* Knob state (optional) */
    int have_knobs;
    struct bv_knobs k;
};

static void
_view_cache_save(struct _view_cache *c, struct ged_view_context *v,
    int include_knobs)
{
    if (!c || !v) return;
    struct bv *view = mged_view_context_view(v);
    if (!view) return;
    c->valid = 1;

    c->scale       = bv_scale_get(view);
    c->initial_scale = bv_initial_scale_get(view);
    c->absolute_scale = bv_absolute_scale_get(view);
    c->size        = bv_size_get(view);
    c->inverse_size = bv_inverse_size_get(view);
    c->perspective = bv_perspective_get(view);
    c->local2base  = bv_local2base_get(view);
    c->base2local  = bv_base2local_get(view);
    c->coord       = bv_coord_get(view);
    c->rotate_about= bv_rotate_about_get(view);

    bv_eye_pos_get(c->eye_pos, view);
    bv_keypoint_get(c->keypoint, view);
    bv_aet_get(c->aet, view);

    bv_rotation_get(c->rotation, view);
    bv_center_mat_get(c->center, view);
    bv_model2view_get(c->model2view, view);
    bv_view2model_get(c->view2model, view);
    bv_pmodel2view_get(c->pmodel2view, view);
    bv_pmat_get(c->pmat, view);

    c->have_knobs = include_knobs;
    if (include_knobs) {
	c->k = view->knobs;
    }
}

static void
_view_cache_restore(const struct _view_cache *c, struct ged_view_context *v)
{
    if (!c || !v || !c->valid) return;
    struct bv *view = mged_view_context_view(v);
    if (!view) return;

    bv_scale_state_set(view,
	    c->scale, c->initial_scale, c->absolute_scale,
	    c->size, c->inverse_size);
    bv_unit_conversion_set(view, c->local2base, c->base2local);
    bv_perspective_set(view, c->perspective);
    bv_coord_set(view, c->coord);
    bv_rotate_about_set(view, c->rotate_about);

    bv_eye_pos_set(view, c->eye_pos);
    bv_keypoint_set(view, c->keypoint);
    bv_aet_state_set(view, c->aet);

    bv_rotation_set(view, c->rotation);
    point_t view_center;
    MAT_DELTAS_GET_NEG(view_center, c->center);
    bv_center_set(view, view_center);
    bv_model2view_set(view, c->model2view);
    bv_view2model_set(view, c->view2model);
    bv_pmodel2view_set(view, c->pmodel2view);
    bv_pmat_set(view, c->pmat);

    if (c->have_knobs) {
	view->knobs = c->k;
    }
}

static void
_view_copy_to_staging(struct ged_view_context *dst,
    struct ged_view_context *src, struct mged_state *s, int include_knobs)
{
    if (!dst || !src) return;
    struct bv *dst_view = mged_view_context_view(dst);
    struct bv *src_view = mged_view_context_view(src);
    if (!dst_view || !src_view) return;

    bv_scale_state_set(dst_view,
	    bv_scale_get(src_view),
	    bv_initial_scale_get(src_view),
	    bv_absolute_scale_get(src_view),
	    bv_size_get(src_view),
	    bv_inverse_size_get(src_view));
    bv_coord_set(dst_view, bv_coord_get(src_view));
    bv_rotate_about_set(dst_view, bv_rotate_about_get(src_view));
    bv_perspective_set(dst_view, bv_perspective_get(src_view));

    /* Update db unit conversions */
    bv_unit_conversion_set(dst_view,
	    (s->dbip) ? s->dbip->dbi_local2base : 1.0,
	    (s->dbip) ? s->dbip->dbi_base2local : 1.0);

    point_t view_point;
    bv_eye_pos_get(view_point, src_view);
    bv_eye_pos_set(dst_view, view_point);
    bv_keypoint_get(view_point, src_view);
    bv_keypoint_set(dst_view, view_point);
    bv_aet_get(view_point, src_view);
    bv_aet_state_set(dst_view, view_point);

    mat_t view_mat;
    bv_rotation_get(view_mat, src_view);
    bv_rotation_set(dst_view, view_mat);
    bv_center_mat_get(view_mat, src_view);
    MAT_DELTAS_GET_NEG(view_point, view_mat);
    bv_center_set(dst_view, view_point);
    bv_model2view_get(view_mat, src_view);
    bv_model2view_set(dst_view, view_mat);
    bv_view2model_get(view_mat, src_view);
    bv_view2model_set(dst_view, view_mat);
    bv_pmodel2view_get(view_mat, src_view);
    bv_pmodel2view_set(dst_view, view_mat);
    bv_pmat_get(view_mat, src_view);
    bv_pmat_set(dst_view, view_mat);

    if (include_knobs) {
	dst_view->knobs = src_view->knobs;
    }
}

static void
_view_copy_from_staging(struct ged_view_context *dst,
    struct ged_view_context *src, int include_knobs)
{
    if (!dst || !src) return;
    struct bv *dst_view = mged_view_context_view(dst);
    struct bv *src_view = mged_view_context_view(src);
    if (!dst_view || !src_view) return;

    bv_scale_state_set(dst_view,
	    bv_scale_get(src_view),
	    bv_initial_scale_get(src_view),
	    bv_absolute_scale_get(src_view),
	    bv_size_get(src_view),
	    bv_inverse_size_get(src_view));
    bv_coord_set(dst_view, bv_coord_get(src_view));
    bv_rotate_about_set(dst_view, bv_rotate_about_get(src_view));
    bv_perspective_set(dst_view, bv_perspective_get(src_view));

    point_t view_point;
    bv_eye_pos_get(view_point, src_view);
    bv_eye_pos_set(dst_view, view_point);
    bv_keypoint_get(view_point, src_view);
    bv_keypoint_set(dst_view, view_point);
    bv_aet_get(view_point, src_view);
    bv_aet_state_set(dst_view, view_point);

    mat_t view_mat;
    bv_rotation_get(view_mat, src_view);
    bv_rotation_set(dst_view, view_mat);
    bv_center_mat_get(view_mat, src_view);
    MAT_DELTAS_GET_NEG(view_point, view_mat);
    bv_center_set(dst_view, view_point);
    bv_model2view_get(view_mat, src_view);
    bv_model2view_set(dst_view, view_mat);
    bv_view2model_get(view_mat, src_view);
    bv_view2model_set(dst_view, view_mat);
    bv_pmodel2view_get(view_mat, src_view);
    bv_pmodel2view_set(dst_view, view_mat);
    bv_pmat_get(view_mat, src_view);
    bv_pmat_set(dst_view, view_mat);

    if (include_knobs) {
	dst_view->knobs = src_view->knobs;
    }
}

static void
_view_update_rate_flags_viewonly(struct mged_state *s)
{
    /* Mirror legacy flag semantics (view path) */
    /* NOTE: Assumes view_state->k already contains the up-to-date retained
     * view knob values (done in cmd_view after a knob subcommand succeeds.) */
    view_state->k.rot_view_active = (!ZERO(view_state->k.rot_view[X]) ||
				!ZERO(view_state->k.rot_view[Y]) ||
				!ZERO(view_state->k.rot_view[Z])) ? 1 : 0;
    view_state->k.trans_view_active = (!ZERO(view_state->k.trans_view[X]) ||
				!ZERO(view_state->k.trans_view[Y]) ||
				!ZERO(view_state->k.trans_view[Z])) ? 1 : 0;
    view_state->k.rot_model_active = (!ZERO(view_state->k.rot_model[X]) ||
				!ZERO(view_state->k.rot_model[Y]) ||
				!ZERO(view_state->k.rot_model[Z])) ? 1 : 0;
    view_state->k.trans_model_active = (!ZERO(view_state->k.trans_model[X]) ||
				!ZERO(view_state->k.trans_model[Y]) ||
				!ZERO(view_state->k.trans_model[Z])) ? 1 : 0;
    view_state->k.scale_rate_active = (!ZERO(view_state->k.scale_rate)) ? 1 : 0;
    mged_refresh_request_view(s, view_state, GED_VIEW_REFRESH_VIEW);
}

static void
_view_maybe_baseline_reset(struct mged_state *s, int do_reset)
{
    if (!s || !do_reset) return;
    (void)mged_svbase(s);
    /* After mged_svbase the canonical (legacy) source of truth is
     * view_state->k. Keep the retained view knob record in sync so a
     * subsequent "view knob" sees the reset values. */
    if (view_state && view_state->vs_gvp)
	mged_view_state_view(view_state)->knobs = view_state->k;
}

/* Calculate focused hash of a subset of the view to detect mutation of view
 * transform & knob state.  This deliberately ignores draw-scene contents,
 * settings pointers, and unrelated UI fields to minimize false positives. */
static unsigned long long
_view_mutation_hash(struct mged_state *ms, struct ged_view_context *v)
{
    if (!v) return 0ULL;
    struct bv *view = mged_view_context_view(v);
    if (!view) return 0ULL;

    struct bu_data_hash_state *state = bu_data_hash_create();
    if (!state) return 0ULL;

    fastf_t view_scale = bv_scale_get(view);
    fastf_t view_initial_scale = bv_initial_scale_get(view);
    fastf_t view_absolute_scale = bv_absolute_scale_get(view);
    fastf_t view_size = bv_size_get(view);
    fastf_t view_isize = bv_inverse_size_get(view);
    fastf_t view_perspective = bv_perspective_get(view);
    mat_t view_center;
    mat_t view_rotation;
    mat_t model2view;
    mat_t view2model;
    mat_t pmodel2view;
    mat_t pmat;
    vect_t eye_pos;
    vect_t keypoint;
    vect_t aet;
    char coord = bv_coord_get(view);
    char rotate_about = bv_rotate_about_get(view);

    bv_center_mat_get(view_center, view);
    bv_rotation_get(view_rotation, view);
    bv_model2view_get(model2view, view);
    bv_view2model_get(view2model, view);
    bv_pmodel2view_get(pmodel2view, view);
    bv_pmat_get(pmat, view);
    bv_eye_pos_get(eye_pos, view);
    bv_keypoint_get(keypoint, view);
    bv_aet_get(aet, view);

    /* Core scalar transforms */
    bu_data_hash_update(state, &view_scale, sizeof(view_scale));
    bu_data_hash_update(state, &view_initial_scale, sizeof(view_initial_scale));
    bu_data_hash_update(state, &view_absolute_scale, sizeof(view_absolute_scale));
    bu_data_hash_update(state, &view_size, sizeof(view_size));
    bu_data_hash_update(state, &view_isize, sizeof(view_isize));
    bu_data_hash_update(state, &view_perspective, sizeof(view_perspective));

    /* Orientation / position / projection related */
    bu_data_hash_update(state, &view_center, sizeof(mat_t));
    bu_data_hash_update(state, &view_rotation, sizeof(mat_t));
    bu_data_hash_update(state, &model2view, sizeof(mat_t));
    bu_data_hash_update(state, &view2model, sizeof(mat_t));
    bu_data_hash_update(state, &pmodel2view, sizeof(mat_t));
    bu_data_hash_update(state, &pmat, sizeof(mat_t));

    /* Camera descriptive vectors */
    bu_data_hash_update(state, &eye_pos, sizeof(vect_t));
    bu_data_hash_update(state, &keypoint, sizeof(vect_t));
    bu_data_hash_update(state, &aet, sizeof(vect_t));

    /* Coordinate & rotate about modes */
    bu_data_hash_update(state, &coord, sizeof(char));
    bu_data_hash_update(state, &rotate_about, sizeof(char));

    /* Knob state (rates + absolute values + flags + origins) */
    bv_knobs_hash(&view->knobs, state);

    /*
     * If we are in an edit mode (solid or object) include the active edit
     * transform state so that mutations caused by -e (edit) knob operations
     * or other edit-mode transform updates register as view mutations for
     * staging/rollback decisions.  We deliberately hash only the geometric
     * transform subset and associated accumulators, excluding user pointers
     * and primitive-specific/internal editing data.
     */
    if (ms && ms->s_edit && ms->s_edit->e &&
	    (ms->global_editing_state == ST_S_EDIT ||
	     ms->global_editing_state == ST_O_EDIT)) {
	struct rt_edit *e = ms->s_edit->e;
	/* Core accumulated transform matrices */
	bu_data_hash_update(state, &e->model_changes, sizeof(mat_t));
	bu_data_hash_update(state, &e->acc_rot_sol, sizeof(mat_t));
	bu_data_hash_update(state, &e->model2objview, sizeof(mat_t));
	/* Scale accumulators */
	bu_data_hash_update(state, &e->acc_sc_sol, sizeof(e->acc_sc_sol));
	bu_data_hash_update(state, &e->acc_sc_obj, sizeof(e->acc_sc_obj));
	bu_data_hash_update(state, &e->acc_sc, sizeof(e->acc_sc));
	/* Edit knob state */
	rt_edit_knobs_hash(&e->k, state);
    }

    unsigned long long hv = bu_data_hash_val(state);
    bu_data_hash_destroy(state);
    return hv;
}

int
cmd_view(ClientData clientData, Tcl_Interp *interpreter, int argc, const char *argv[])
{
    struct cmdtab *ctp = (struct cmdtab *)clientData;
    MGED_CK_CMD(ctp);
    struct mged_state *s = ctp->s;

    if (s->gedp == GED_NULL) {
	return TCL_OK;
    }

    if (argc < 2) {
	if (!ged_view_active_ctx(s->gedp))
	    ged_view_active_ctx_set(s->gedp, view_state->vs_gvp);
	int ret = run_ged_async(s, [&]() -> int { return ged_exec_view(s->gedp, argc, (const char **)argv); });
	GED_OUTPUT;
	return (ret == BRLCAD_OK || (ret & GED_HELP)) ? TCL_OK : TCL_ERROR;
    }

    const int is_knob = _view_is_knob(argc, argv);
    const int baseline_reset = _view_is_baseline_reset(argc, argv);

    struct ged_view_context *mged_view = view_state->vs_gvp;

    /* Determine staging context */
    int shared_view = 0;
    int created_temp = 0;
    struct ged_view_context *staging = NULL;

    struct ged_view_context *active_view = ged_view_active_ctx(s->gedp);
    if (active_view) {
	if (active_view == mged_view) {
	    shared_view = 1;
	    staging = active_view;
	} else {
	    staging = active_view;
	}
    } else {
	/* No existing ged_gvp: create ephemeral staging view */
	staging = ged_view_context_create();
	created_temp = 1;
	/* Carry over dimensions for screen-dependent ops */
	if (mged_view) {
	    struct bv *staging_view = mged_view_context_view(staging);
	    struct bv *mged_bv = mged_view_context_view(mged_view);
	    bv_dimensions_set(staging_view, bv_width_get(mged_bv), bv_height_get(mged_bv));
	}
    }

    /* If distinct and pre-existing, snapshot what we'll overwrite */
    struct _view_cache prev = {};
    if (!shared_view && !created_temp) {
	_view_cache_save(&prev, staging, is_knob);
    }

    /* Snapshot knob state for rollback on error (shared or distinct) */
    struct bv_knobs pre_knob;
    int have_pre_knob = 0;
    if (is_knob && mged_view) {
	struct bv *knob_view = mged_view_context_view(shared_view ? mged_view : staging);
	if (knob_view) {
	    pre_knob = knob_view->knobs;
	    have_pre_knob = 1;
	}
    }

    if (!shared_view) {
	_view_copy_to_staging(staging, mged_view, s, is_knob);
    } else {
	/* Shared path: ensure conversions up to date */
	bv_unit_conversion_set(mged_view_context_view(staging),
		(s->dbip) ? s->dbip->dbi_local2base : 1.0,
		(s->dbip) ? s->dbip->dbi_base2local : 1.0);
    }

    /* For knob operations, ensure the staging (or shared) retained view knob state
     * reflects the current MGED knob state (view_state->k).  This preserves
     * prior "knob ..." (MGED) adjustments when switching to "view knob ...".
     * (We already sync view knob results back into view_state->k after each
     * libged invocation, so this merge is one-way authoritative.) */
    if (is_knob && view_state && view_state->vs_gvp) {
	mged_view_context_view(staging)->knobs = view_state->k;
    }

    /* Point ged at staging (if we created a temp or if distinct) */
    if (created_temp || !shared_view)
	ged_view_active_ctx_set(s->gedp, staging);

    /* Compute pre-mutation hash */
    unsigned long long pre_hash = _view_mutation_hash(s, staging);

    /* Execute libged dispatcher */
    int ret = run_ged_async(s, [&]() -> int { return ged_exec_view(s->gedp, argc, (const char **)argv); });
    GED_OUTPUT;

    if (ret & GED_HELP) {
	/* Restore and cleanup but no propagation */
	if (!shared_view) {
	    if (!created_temp)
		_view_cache_restore(&prev, staging);
	    else {
		ged_view_context_free(staging);
		ged_view_active_ctx_set(s->gedp, NULL);
	    }
	}
	return TCL_OK;
    }

    if (ret != BRLCAD_OK) {
	/* Roll back knob state on error */
	if (is_knob && have_pre_knob) {
	    if (shared_view) {
		mged_view_context_view(mged_view)->knobs = pre_knob;
		view_state->k = pre_knob;
		_view_update_rate_flags_viewonly(s);
	    } else {
		mged_view_context_view(staging)->knobs = pre_knob;
	    }
	}
	if (!shared_view) {
	    if (!created_temp) {
		_view_cache_restore(&prev, staging);
	    } else {
		ged_view_context_free(staging);
		ged_view_active_ctx_set(s->gedp, NULL);
	    }
	}
	return TCL_ERROR;
    }

    /* Success: propagate staging->MGED if distinct */
    if (!shared_view) {
	_view_copy_from_staging(mged_view, staging, is_knob);
	mged_refresh_request_view(s, view_state, GED_VIEW_REFRESH_VIEW);
    }

    /* Copy updated retained-view knobs into view_state->k immediately after a
     * confirmed successful knob mutation, before later operations can exit. */
    if (is_knob) {
	view_state->k = mged_view_state_view(view_state)->knobs;
	_view_update_rate_flags_viewonly(s);
    }

    /* Baseline reset only for reset subcommands */
    if (baseline_reset) {
	_view_maybe_baseline_reset(s, 1);
	if (is_knob)
	    _view_update_rate_flags_viewonly(s);
    }

    /* Post-mutation hash (take from staging before any potential restore decision) */
    unsigned long long post_hash = _view_mutation_hash(s, staging);

    if (!shared_view) {
	if (!created_temp) {
	    /* Automatic detection: if unchanged, restore snapshot; otherwise keep new state */
	    if (post_hash == pre_hash) {
		_view_cache_restore(&prev, staging);
	    }
	} else {
	    /* Ephemeral staging freed; detach from ged */
	    ged_view_context_free(staging);
	    ged_view_active_ctx_set(s->gedp, NULL);
	}
    }

    return TCL_OK;
}


} /* extern "C" */





/*
 * Local Variables:
 * mode: C++
 * tab-width: 8
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
