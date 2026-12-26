#                    B I N D I N G S . T C L
# BRL-CAD
#
# Copyright (c) 2004-2026 United States Government as represented by
# the U.S. Army Research Laboratory.
#
# This library is free software; you can redistribute it and/or
# modify it under the terms of the GNU Lesser General Public License
# version 2.1 as published by the Free Software Foundation.
#
# This library is distributed in the hope that it will be useful, but
# WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
# Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public
# License along with this file; see the file named COPYING for more
# information.
#
###
if ![info exists mged_players] {
    set mged_players {}
}

namespace eval ::brlcad::mged::display {
    variable semantic_input
    variable retry_interval_ms 25
}

proc ::brlcad::mged::display::command_busy {options} {
    expr {[dict exists $options -errorcode] &&
	[dict get $options -errorcode] eq {BRLCAD MGED COMMAND_BUSY}}
}

proc mged_command_busy {options} {
    tailcall ::brlcad::mged::display::command_busy $options
}

proc ::brlcad::mged::display::activate_endpoint {w} {
    global tcl_platform

    if {[catch {::brlcad::mged winset $w} message options]} {
	if {[command_busy $options]} {
	    return
	}
	return -options $options $message
    }

    # Some platforms should not be forced to move keyboard focus on entry.
    if {$tcl_platform(platform) != "windows" &&
	$tcl_platform(os) != "Darwin"} {
	focus $w
    }
}

proc ::brlcad::mged::display::release_endpoint {w} {
    variable retry_interval_ms

    if {![winfo exists $w]} {
	return
    }

    if {[catch {
	::brlcad::mged winset $w
	::brlcad::mged dm idle
    } message options]} {
	if {[command_busy $options]} {
	    # A mouse pick may pump events while an edit command runs.  Defer
	    # the release until its shared GED state is available again.
	    after $retry_interval_ms [list ::brlcad::mged::display::release_endpoint $w]
	    return
	}
	return -options $options $message
    }
}

proc ::brlcad::mged::display::bind_endpoint {w} {
    global hot_key
    global forwarding_key
    variable semantic_input

    # KeySym for <F9> --> 0xffc6 --> 65478
    set hot_key 65478
    set semantic_input($w) 1

    bind $w <Enter> [list ::brlcad::mged::display::activate_endpoint $w]

    #default mouse bindings
    default_mouse_bindings $w

    #default key bindings
    set forwarding_key($w) 0
    semantic_key_bindings $w
}

proc print_return_val str {
    if {$str != ""} {
	distribute_text "" "" $str
	stuff_str $str
    }
}

if ![info exists mged_default(pane_key_bindings)] {
    set mged_default(pane_key_bindings) "\tKey Sequence\t\tBehavior
\ta\t\t\ttoggle angle distance cursor (ADC)
\te\t\t\ttoggle edit axes
\tm\t\t\ttoggle model axes
\tv\t\t\ttoggle view axes
\ti\t\t\tadvance illumination pointer forward
\tI\t\t\tadvance illumination pointer backward
\tp\t\t\tsimulate mouse press (i.e. to pick a solid)
\t3\t\t\tview - ae 35 25
\t4\t\t\tview - ae 45 45
\tf\t\t\tfront view
\tt\t\t\ttop view
\tb\t\t\tbottom view
\tl\t\t\tleft view
\tr\t\t\tright view
\tR\t\t\trear view
\ts\t\t\tenter solid illumination state
\to\t\t\tenter object illumination state
\tq\t\t\treject edit
\tu\t\t\tzero knobs and sliders
\t<F1>\t\t\ttoggle depthcue
\t<F2>\t\t\ttoggle zclip
\t<F3>\t\t\ttoggle perspective
\t<F4>\t\t\ttoggle zbuffer
\t<F5>\t\t\ttoggle lighting
\t<F6>\t\t\ttoggle perspective angle
\t<F7>\t\t\ttoggle faceplate
\t<F8>\t\t\ttoggle faceplate GUI
\t<F9>\t\t\ttoggle keystroke forwarding
\t<F12>\t\t\tzero knobs
\t<Left>\t\t\tabsolute rotate about y axis
\t<Right>\t\t\tabsolute rotate about y axis
\t<Down>\t\t\tabsolute rotate about x axis
\t<Up>\t\t\tabsolute rotate about x axis
\t<Shift-Left>\t\tabsolute translate in X direction
\t<Shift-Right>\t\tabsolute translate in X direction
\t<Shift-Down>\t\tabsolute translate in Z direction
\t<Shift-Up>\t\tabsolute translate in Z direction
\t<Control-Shift-Left>\tabsolute rotate about z axis
\t<Control-Shift-Right>\tabsolute rotate about z axis
\t<Control-Shift-Down>\tabsolute translate in Y direction
\t<Control-Shift-Up>\tabsolute translate in Y direction
\t<Control-n>\t\tgoto next view
\t<Control-p>\t\tgoto previous view
\t<Control-t>\t\ttoggle between the current view and the last view"
}

proc default_key_bindings { w } {
    # common view shortcuts
    bind $w 2 "[list ::brlcad::mged winset $w]; ae 35 -25; break"
    bind $w 3 "[list ::brlcad::mged winset $w]; press 35,25; break"
    bind $w 4 "[list ::brlcad::mged winset $w]; press 45,45; break"
    bind $w 5 "[list ::brlcad::mged winset $w]; ae 145 25; break"
    bind $w 6 "[list ::brlcad::mged winset $w]; ae 215 25; break"
    bind $w 7 "[list ::brlcad::mged winset $w]; ae 325 25; break"

    # default key shortcuts
    bind $w a "[list ::brlcad::mged winset $w]; adc; break"
    bind $w b "[list ::brlcad::mged winset $w]; press bottom; break"
    bind $w c "open_cmd_win id_0"
    bind $w e "[list ::brlcad::mged winset $w]; rset ax edit_draw !; update_gui $w edit_draw \[rset ax edit_draw\]; break"
    bind $w f "[list ::brlcad::mged winset $w]; press front; break"
    bind $w i "[list ::brlcad::mged winset $w]; aip f; break"
    bind $w l "[list ::brlcad::mged winset $w]; press left; break"
    bind $w m "[list ::brlcad::mged winset $w]; rset ax model_draw !; update_gui $w model_draw \[rset ax model_draw\]; break"
    bind $w o "[list ::brlcad::mged winset $w]; press oill; break"
    bind $w p "[list ::brlcad::mged winset $w]; M 1 0 0; break"
    bind $w q "[list ::brlcad::mged winset $w]; press reject; break"
    bind $w r "[list ::brlcad::mged winset $w]; press right; break"
    bind $w s "[list ::brlcad::mged winset $w]; press sill; break"
    bind $w t "[list ::brlcad::mged winset $w]; press top; break"
    bind $w u "[list ::brlcad::mged winset $w]; svb; break"
    bind $w v "[list ::brlcad::mged winset $w]; rset ax view_draw !; update_gui $w view_draw \[rset ax view_draw\]; break"

    # default shift+key shortcuts
    bind $w A "[list ::brlcad::mged winset $w]; press accept; break"
    bind $w I "[list ::brlcad::mged winset $w]; aip b; break"
    bind $w N "[list ::brlcad::mged winset $w]; puts \[nirt -b\]; break"
    bind $w P "[list ::brlcad::mged winset $w]; catch {sed_apply}; break"
    bind $w R "[list ::brlcad::mged winset $w]; press rear; break"
    bind $w S "[list ::brlcad::mged winset $w]; catch {sed_reset}; break"

    # default control+key shortcuts
    bind $w <Control-n> "[list ::brlcad::mged winset $w]; ::brlcad::mged view_ring next; break"
    bind $w <Control-p> "[list ::brlcad::mged winset $w]; ::brlcad::mged view_ring prev; break"
    bind $w <Control-t> "[list ::brlcad::mged winset $w]; ::brlcad::mged view_ring toggle; break"

    # shift grips navigation
    bind $w <Control-Shift-Down> "[list ::brlcad::mged winset $w]; knob -i aY \$mged_default(tran_factor); break"
    bind $w <Control-Shift-Left> "[list ::brlcad::mged winset $w]; knob -i az \$mged_default(rot_factor); break"
    bind $w <Control-Shift-Right> "[list ::brlcad::mged winset $w]; knob -i az -\$mged_default(rot_factor); break"
    bind $w <Control-Shift-Up> "[list ::brlcad::mged winset $w]; knob -i aY -\$mged_default(tran_factor); break"
    bind $w <Down> "[list ::brlcad::mged winset $w]; knob -i ax \$mged_default(rot_factor); break"
    bind $w <Left> "[list ::brlcad::mged winset $w]; knob -i ay -\$mged_default(rot_factor); break"
    bind $w <Right> "[list ::brlcad::mged winset $w]; knob -i ay \$mged_default(rot_factor); break"
    bind $w <Up> "[list ::brlcad::mged winset $w]; knob -i ax -\$mged_default(rot_factor); break"
    bind $w <Shift-Down> "[list ::brlcad::mged winset $w]; knob -i aZ -\$mged_default(tran_factor); break"
    bind $w <Shift-Left> "[list ::brlcad::mged winset $w]; knob -i aX \$mged_default(tran_factor); break"
    bind $w <Shift-Right> "[list ::brlcad::mged winset $w]; knob -i aX -\$mged_default(tran_factor); break"
    bind $w <Shift-Up> "[list ::brlcad::mged winset $w]; knob -i aZ \$mged_default(tran_factor); break"

    # function keys (settings)
    foreach {key property setting} {
	F1 renderer.depth_cue depthcue
	F2 view.zclip zclip
	F4 renderer.depth_test zbuffer
	F5 renderer.lighting lighting
    } {
	bind $w <$key> "[list ::brlcad::mged winset $w];
	    [list ::brlcad::mged dm set $property !];
	    [list update_gui $w $setting] \[expr {\[[list ::brlcad::mged dm get $property]\] ? 1 : 0}\];
	    break"
    }
    bind $w <F3> "[list ::brlcad::mged winset $w]; set perspective_mode !; update_gui $w perspective_mode \$perspective_mode; break"
    bind $w <F6> "[list ::brlcad::mged winset $w]; set toggle_perspective !; break"
    bind $w <F7> "[list ::brlcad::mged winset $w]; set faceplate !; update_gui $w faceplate \$faceplate; break"
    bind $w <F8> "[list ::brlcad::mged winset $w]; set orig_gui !; update_gui $w orig_gui \$orig_gui; break"
    bind $w <F9> "toggle_forward_key_bindings $w; update_gui $w forward_keys \$forwarding_key($w); break"
    bind $w <F12> "[list ::brlcad::mged winset $w]; knob zero; break"

    # interrupt
    bind $w <Escape> "[list ::brlcad::mged winset $w]; reset_everything $w; break"

    # Throw away other key events
    bind $w <KeyPress> {
	break
    }
}

proc ::brlcad::mged::display::semantic_key_bindings {w} {
    default_key_bindings $w

    # The endpoint owns these unmodified semantic view actions.  Shift-A
    # remains MGED's accept binding, so only lower-case a is removed.
    foreach key {2 3 4 5 6 7 a b e f l m r t v} {
	bind $w $key {}
    }
    # Perspective and faceplate policy are MGED-owned endpoint actions.  Native
    # bindings must be absent or one physical key press applies policy twice.
    bind $w <F3> {}
    bind $w <F6> {}
    bind $w <F7> {}
    bind $w <F8> {}

    # The Tk Obol X11 host turns physical wheel buttons into the same
    # endpoint action used by Qt.  Do not generate a second Tcl zoom event.
    if {$::tcl_platform(platform) == "unix" && $::tcl_platform(os) != "Darwin"} {
	bind $w <MouseWheel> {}
	bind $w <Button-4> {}
	bind $w <Button-5> {}
    }
    bind $w R {}
}

proc reset_everything { w } {
    global mged_gui

    # stop all the spinning
    knob zero

    # stop all the editing
    press reject
    
    # restore default mouse behavior
    set id [get_player_id_dm $w]
    set mged_gui($id,mouse_behavior) d
    set_mouse_behavior $id
}

proc set_forward_keys { w val } {
    global forwarding_key

    set forwarding_key($w) $val
    if {$forwarding_key($w)} {
	forward_key_bindings $w
    } elseif {[info exists ::brlcad::mged::display::semantic_input($w)]} {
	::brlcad::mged::display::semantic_key_bindings $w
    } else {
	default_key_bindings $w
    }
}

proc toggle_forward_key_bindings { w } {
    global forwarding_key

    if {$forwarding_key($w)} {
	if {[info exists ::brlcad::mged::display::semantic_input($w)]} {
	    ::brlcad::mged::display::semantic_key_bindings $w
	} else {
	    default_key_bindings $w
	}
	set forwarding_key($w) 0
    } else {
	forward_key_bindings $w
	set forwarding_key($w) 1
    }
}

proc forward_key_bindings { w } {
    set id [get_player_id_dm $w]

    if {$id == "mged"} {
	return
    }

    # First, unset the default key bindings
    bind $w a {}
    bind $w e {}
    bind $w m {}
    bind $w v {}
    bind $w i {}
    bind $w I {}
    bind $w p {}
    bind $w 2 {}
    bind $w 3 {}
    bind $w 4 {}
    bind $w 5 {}
    bind $w 6 {}
    bind $w 7 {}
    bind $w f {}
    bind $w t {}
    bind $w b {}
    bind $w l {}
    bind $w N {}
    bind $w r {}
    bind $w R {}
    bind $w s {}
    bind $w o {}
    bind $w q {}
    bind $w u {}
    bind $w c {}
    bind $w A {}
    bind $w P {}
    bind $w S {}
    bind $w <F1> {}
    bind $w <F2> {}
    bind $w <F3> {}
    bind $w <F4> {}
    bind $w <F5> {}
    bind $w <F6> {}
    bind $w <F7> {}
    bind $w <F8> {}
    bind $w <F12> {}

    bind $w <Left> {}
    bind $w <Right> {}
    bind $w <Down> {}
    bind $w <Up> {}
    bind $w <Shift-Left> {}
    bind $w <Shift-Right> {}
    bind $w <Shift-Down> {}
    bind $w <Shift-Up> {}
    bind $w <Control-Shift-Left> {}
    bind $w <Control-Shift-Right> {}
    bind $w <Control-Shift-Down> {}
    bind $w <Control-Shift-Up> {}

    bind $w <Control-n> {}
    bind $w <Control-p> {}
    bind $w <Control-t> {}

    bind $w <Escape> {}

    set cmd_text [mged_cmd_text $id]

    # The focus commands in the binding below ensure the command widget
    # receives the forwarded event.
    bind $w <KeyPress> "\
	    focus $cmd_text;\
	    set mged_gui($cmd_text,insert_char_flag) 1;\
	    event generate $cmd_text <KeyPress> -state %s -keysym %K;\
	    set mged_gui($cmd_text,insert_char_flag) 0;\
	    focus %W;\
	    break"
}

proc default_mouse_bindings { w } {
    global no_focus_hack
    global transform
    global tcl_platform

    # default button bindings
    if {![regexp {^[0-9]+} $::tcl_platform(osVersion) osMajorVersion]} {
	set osMajorVersion 0
    }

    if {[info exists no_focus_hack] && $no_focus_hack} {
	bind $w <1> "[list ::brlcad::mged winset $w]; zoom 0.5; break"
	bind $w <2> "[list ::brlcad::mged winset $w]; set tmpstr \[::brlcad::mged dm m %x %y\]; print_return_val \$tmpstr; break"
	bind $w <3> "[list ::brlcad::mged winset $w]; zoom 2.0; break"

	# Mouse wheel fun with Tcl/Tk - see https://wiki.tcl-lang.org/page/mousewheel
	bind $w <MouseWheel> "[list ::brlcad::mged winset $w]; focus $w; if {%D < 0} {zoom 0.9} else {zoom 1.1}"
	bind $w <Button-4> {event generate [focus] <MouseWheel> -delta  120}
	bind $w <Button-5> {event generate [focus] <MouseWheel> -delta -120}

	if {$::tcl_platform(os) == "Darwin"} {
	    # Mac option-key emulates mouse 2 (doesn't work?)
	    bind $w <Option-ButtonPress-1> "[list ::brlcad::mged winset $w]; set tmpstr \[::brlcad::mged dm m %x %y\]; print_return_val \$tmpstr; break"
	    # Mac command-key emulates mouse 3
	    bind $w <Mod2-ButtonPress-1> "[list ::brlcad::mged winset $w]; zoom 2.0; break"
	}
    } else {
	bind $w <1> "[list ::brlcad::mged winset $w]; focus $w; zoom 0.5; break"
	bind $w <2> "[list ::brlcad::mged winset $w]; focus $w; set tmpstr \[::brlcad::mged dm m %x %y\]; print_return_val \$tmpstr; break"
	bind $w <3> "[list ::brlcad::mged winset $w]; focus $w; zoom 2.0; break"

	# Mouse wheel fun with Tcl/Tk - see https://wiki.tcl-lang.org/page/mousewheel
	bind $w <MouseWheel> "[list ::brlcad::mged winset $w]; focus $w; if {%D < 0} {zoom 0.9} else {zoom 1.1}; break"
	bind $w <Button-4> {event generate [focus] <MouseWheel> -delta  120}
	bind $w <Button-5> {event generate [focus] <MouseWheel> -delta -120}

	if {$::tcl_platform(os) == "Darwin"} {
	    # Mac command-key emulates mouse 2 (doesn't work?)
	    bind $w <Option-ButtonPress-1> "[list ::brlcad::mged winset $w]; focus $w; set tmpstr \[::brlcad::mged dm m %x %y\]; print_return_val \$tmpstr; break"
	    # Mac command-key emulates mouse 3
	    bind $w <Mod2-ButtonPress-1> "[list ::brlcad::mged winset $w]; focus $w; zoom 2.0; break"
	}
    }

    bind $w <ButtonRelease> "[list ::brlcad::mged::display::release_endpoint $w]; break"
    # Tk Obol dispatches native motion through its endpoint handler.
    bind $w <Motion> {break}
    set modifier_keys {Control_L Control_R Shift_L Shift_R Alt_L Alt_R}
    foreach modifier_key $modifier_keys {
	bind $w <KeyRelease-$modifier_key> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm idle; break"
    }

    if ![catch {adc draw} result] {
	set adcflag $result
    } else {
	set adcflag 0
    }

    if {$adcflag == "1" && $transform == "a"} {
	bind $w <Shift-ButtonPress-1> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm adc t %x %y; \
		shift_grip_hints $w \"Translate ADC\"; break"
	bind $w <Shift-ButtonPress-2> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm adc t %x %y; \
		shift_grip_hints $w \"Translate ADC\"; break"
	bind $w <Shift-ButtonPress-3> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm adc d %x %y; \
		shift_grip_hints $w \"Translate Tick Distance\"; break"

	bind $w <Control-ButtonPress-1> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm adc 1 %x %y; \
		shift_grip_hints $w \"Rotate Angle 1\"; break"
	bind $w <Control-ButtonPress-2> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm adc 2 %x %y; \
		shift_grip_hints $w \"Rotate Angle 2\"; break"
	bind $w <Control-ButtonPress-3> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm adc d %x %y; \
		shift_grip_hints $w \"Translate Tick Distance\"; break"

	bind $w <Shift-Control-ButtonPress-1> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm adc d %x %y; \
		shift_grip_hints $w \"Translate Tick Distance\"; break"
	bind $w <Shift-Control-ButtonPress-2> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm adc d %x %y; \
		shift_grip_hints $w \"Translate Tick Distance\"; break"
	bind $w <Shift-Control-ButtonPress-3> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm adc d %x %y; \
		shift_grip_hints $w \"Translate Tick Distance\"; break"

	#constrained adc defaults
	bind $w <Alt-Shift-ButtonPress-1> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm con a x %x %y; \
		shift_grip_hints $w \"X Translate ADC\"; break"
	bind $w <Alt-Shift-ButtonPress-2> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm con a y %x %y; \
		shift_grip_hints $w \"Y Translate ADC\"; break"
	bind $w <Alt-Shift-ButtonPress-3> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm con a d %x %y; \
		shift_grip_hints $w \"Translate Tick Distance\"; break"

	bind $w <Alt-Control-ButtonPress-1> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm con a 1 %x %y; \
		shift_grip_hints $w \"Rotate Angle 1\"; break"
	bind $w <Alt-Control-ButtonPress-2> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm con a 2 %x %y; \
		shift_grip_hints $w \"Rotate Angle 2\"; break"
	bind $w <Alt-Control-ButtonPress-3> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm con a d %x %y; \
		shift_grip_hints $w \"Translate Tick Distance\"; break"

	bind $w <Alt-Shift-Control-ButtonPress-1> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm con a d %x %y; \
		shift_grip_hints $w \"Translate Tick Distance\"; break"
	bind $w <Alt-Shift-Control-ButtonPress-2> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm con a d %x %y; \
		shift_grip_hints $w \"Translate Tick Distance\"; break"
	bind $w <Alt-Shift-Control-ButtonPress-3> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm con a d %x %y; \
		shift_grip_hints $w \"Translate Tick Distance\"; break"
    } else {
	bind $w <Shift-ButtonPress-1> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm am t %x %y; \
		shift_grip_hints $w Translate; break"
	bind $w <Shift-ButtonPress-2> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm am t %x %y; \
		shift_grip_hints $w Translate; break"
	bind $w <Shift-ButtonPress-3> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm am t %x %y; \
		shift_grip_hints $w Translate; break"

	bind $w <Control-ButtonPress-1> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm am r %x %y; \
		shift_grip_hints $w Rotate; break"
	bind $w <Control-ButtonPress-2> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm am r %x %y; \
		shift_grip_hints $w Rotate; break"
	bind $w <Control-ButtonPress-3> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm am r %x %y; \
		shift_grip_hints $w Rotate; break"

	bind $w <Shift-Control-ButtonPress-1> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm am s %x %y; \
		shift_grip_hints $w Scale/Zoom; break"
	bind $w <Shift-Control-ButtonPress-2> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm am s %x %y; \
		shift_grip_hints $w Scale/Zoom; break"
	bind $w <Shift-Control-ButtonPress-3> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm am s %x %y; \
		shift_grip_hints $w Scale/Zoom; break"

	#constrained defaults
	bind $w <Alt-Shift-ButtonPress-1> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm con t x %x %y; \
		shift_grip_hints $w \"X Translation\"; break"
	bind $w <Alt-Shift-ButtonPress-2> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm con t y %x %y; \
		shift_grip_hints $w \"Y Translation\"; break"
	bind $w <Alt-Shift-ButtonPress-3> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm con t z %x %y; \
		shift_grip_hints $w \"Z Translation\"; break"

	bind $w <Alt-Control-ButtonPress-1> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm con r x %x %y; \
		shift_grip_hints $w \"X Rotation\"; break"
	bind $w <Alt-Control-ButtonPress-2> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm con r y %x %y; \
		shift_grip_hints $w \"Y Rotation\"; break"
	bind $w <Alt-Control-ButtonPress-3> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm con r z %x %y; \
		shift_grip_hints $w \"Z Rotation\"; break"

	bind $w <Alt-Shift-Control-ButtonPress-1> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm con s x %x %y; \
		scale_shift_grip_hints $w X; break"
	bind $w <Alt-Shift-Control-ButtonPress-2> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm con s y %x %y; \
		scale_shift_grip_hints $w Y; break"
	bind $w <Alt-Shift-Control-ButtonPress-3> "[list ::brlcad::mged winset $w]; ::brlcad::mged dm con s z %x %y; \
		scale_shift_grip_hints $w Z; break"

    }

    # The endpoint bindtag precedes this application tag and owns these MGED
    # action lifecycles in both standard and ADC transform modes.  Exact Tcl
    # breaks prevent the generic bindings from applying an action twice.
    if {[info exists ::brlcad::mged::display::semantic_input($w)]} {
	# The endpoint action layer owns MGED's complete middle-button
	# mouse-behavior lifecycle, including rubber-band completion, plus the
	# one-shot unmodified left/right zoom actions.
	bind $w <ButtonPress-1> {break}
	bind $w <ButtonPress-2> {break}
	bind $w <ButtonRelease-2> {break}
	bind $w <ButtonPress-3> {break}
	foreach modifier_key $modifier_keys {
	    bind $w <KeyRelease-$modifier_key> {break}
	}
	foreach modifiers {Shift Control Shift-Control Alt-Shift Alt-Control Alt-Shift-Control} {
	    foreach button {1 2 3} {
		bind $w <$modifiers-ButtonPress-$button> {break}
		bind $w <$modifiers-ButtonRelease-$button> {break}
	    }
	}
    }
}

proc shift_grip_hints { w hint } {
    global mged_display
    global mged_gui
    global win_to_id

    if ![info exists win_to_id($w)] {
	return
    }

    set id $win_to_id($w)
    set mged_gui($id,illum_label) $hint
}

proc scale_shift_grip_hints { w axis } {
    if {[status state] == "OBJ EDIT"} {
	shift_grip_hints $w "$axis Scale"
    } else {
	shift_grip_hints $w "Scale/Zoom"
    }
}

proc update_gui { w vname val } {
    global mged_players
    global mged_gui

    foreach id $mged_players {
	if {$mged_gui($id,active_pane) == $w} {
	    set mged_gui($id,$vname) $val
	    return
	}
    }
}


# Local Variables:
# mode: Tcl
# tab-width: 8
# c-basic-offset: 4
# tcl-indent-level: 4
# indent-tabs-mode: t
# End:
# ex: shiftwidth=4 tabstop=8
