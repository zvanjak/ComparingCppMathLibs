#!/bin/bash
# Run Blaze Demo Application
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
"$SCRIPT_DIR/build/src/app_blaze/Blaze_DemoApp"
