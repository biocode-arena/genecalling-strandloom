#!/bin/sh
set -eu
tool_dir=$(dirname "$0")
if [ ! -x "$tool_dir/strandloom" ]; then
    "$tool_dir/build.sh"
fi
exec "$tool_dir/strandloom" "$@"
