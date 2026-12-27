#!/usr/bin/env bash
# Shared display checks for qged integration-test scripts.

qged_changed_pixels()
{
    # ImageMagick reports either the absolute count or the count followed
    # by a normalized score.  Exit 1 means different images, 2 means error.
    local metric status=0
    metric=$(LC_ALL=C compare -metric AE "$@" null: 2>&1) || status=$?
    if ((status <= 1)) && [[ "$metric" =~ ^([0-9]+)([[:space:]]+\([0-9.eE+-]+\))?$ ]]; then
	printf '%s\n' "${BASH_REMATCH[1]}"
    else
	printf 'Invalid ImageMagick comparison (status %d): %s\n' "$status" "$metric" >&2
	return 1
    fi
}

qged_camera_snapshot()
{
    jq -ce --arg image "/$2" '
        last(.samples[] | select(.action == "checkpoint" and
            ((.checkpoint // "") | endswith($image)))) | {
            position: [.camera_position_x, .camera_position_y, .camera_position_z],
            target: [.camera_target_x, .camera_target_y, .camera_target_z],
            orientation: [.camera_orientation_angle, .camera_orientation_axis_x,
                .camera_orientation_axis_y, .camera_orientation_axis_z],
            model_view_size, orthographic_height: .camera_orthographic_height,
            focal_distance: .camera_focal_distance,
            near_distance: .camera_near_distance, far_distance: .camera_far_distance
        }
    ' "$1"
}

qged_same_framing()
{
    # Orthographic eye distance tracks the largest view since a structural
    # edit. Compare framing per brl_obol_matrices.txt. Recovering the target
    # from a float eye and focal distance loses precision at that scale.
    jq -en --slurpfile actual "$1" --slurpfile expected "$2" '
        def finite: type == "number" and . == . and fabs < 1.0e300;
        def valid:
            ([.model_view_size, .orthographic_height, .near_distance,
              .focal_distance, .far_distance] | all(finite and . > 0)) and
            (.near_distance < .focal_distance and .focal_distance < .far_distance) and
            ([.position[], .orientation[], .target[]] | all(finite));
        $actual[0] as $a | $expected[0] as $b |
        ($a != null and $b != null) and ($a | valid) and ($b | valid) and
        (["model_view_size", "orthographic_height"] | all(. as $k |
            (($a[$k] - $b[$k]) | fabs) <= 1.0e-6 * $a[$k])) and
        all(range(4); (($a.orientation[.] - $b.orientation[.]) | fabs) <= 1.0e-6) and
        all(range(3); (($a.target[.] - $b.target[.]) | fabs) <=
            (2.0e-7 * ([$a.focal_distance, $b.focal_distance,
                ($a.target[.] | fabs), ($b.target[.] | fabs)] | max)))
    '
}

qged_test_display_available()
{
    [[ -n "${DISPLAY:-}" ]] || return 1

    # A stale DISPLAY is common after a desktop or test X server exits.  Let
    # callers use it when no probe is installed, but do not mistake a defined
    # variable for a working display when xdpyinfo can answer definitively.
    if command -v xdpyinfo >/dev/null 2>&1; then
	    xdpyinfo -display "$DISPLAY" >/dev/null 2>&1
	    return $?
    fi
    return 0
}

qged_test_ensure_display()
{
    local script="$1"
    shift

    [[ "${QT_QPA_PLATFORM:-}" == "offscreen" ]] && return 0
    qged_test_display_available && return 0

    if [[ "${QGED_TEST_XVFB_ACTIVE:-0}" == "1" ]]; then
	echo "ERROR: xvfb-run did not provide a working display" >&2
	exit 2
    fi
    if ! command -v xvfb-run >/dev/null 2>&1; then
	echo "ERROR: a working display or xvfb-run is required" >&2
	exit 2
    fi

    export QGED_TEST_XVFB_ACTIVE=1
    exec xvfb-run -a "$script" "$@"
}
