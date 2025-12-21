#!/bin/bash
# Run Speed Comparison Application
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
"$SCRIPT_DIR/build/src/app_speed_comparison/SpeedComparison"
