#!/bin/bash
# Run MML (My Math Library) Demo Application
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
"$SCRIPT_DIR/build/src/app_mml/MML_DemoApp"
