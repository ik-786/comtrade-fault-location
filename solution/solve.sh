#!/bin/bash
# Reference solution: installs the locator at /app/faultloc.py.
set -euo pipefail
APP_DIR="${APP_DIR:-/app}"
cp "$(dirname "$0")/faultloc.py" "$APP_DIR/faultloc.py"
