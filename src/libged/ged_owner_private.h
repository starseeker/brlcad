/*                 G E D _ O W N E R _ P R I V A T E . H
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */
/** @file ged_owner_private.h
 * Synchronous owner invocation with completion verification.
 */
#ifndef LIBGED_OWNER_PRIVATE_H
#define LIBGED_OWNER_PRIVATE_H

#include "common.h"
#include "bu/log.h"
#include "ged/commands.h"

template <typename Work>
bool ged_owner_invoke_private(struct ged *gedp, Work work)
{
    struct context {
	Work *work;
	bool completed;
    } request = {&work, false};
    const int status = ged_exec_owner_invoke(gedp, [](void *data) -> int {
	context *task_context = static_cast<context *>(data);
	(*task_context->work)();
	task_context->completed = true;
	return 0;
    }, &request);
    if (!status && request.completed)
	return true;
    bu_log("GED owner-context dispatch failed\n");
    return false;
}

#endif /* LIBGED_OWNER_PRIVATE_H */
