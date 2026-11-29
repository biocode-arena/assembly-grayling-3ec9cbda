#!/bin/sh
set -eu
DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ ! -x "$DIR/build/grayling" ]; then
    "$DIR/build.sh"
fi
exec "$DIR/build/grayling" "$@"
