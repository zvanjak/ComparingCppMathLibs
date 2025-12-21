#!/bin/bash
# Run Demo Applications
# Usage: ./run_demo.sh [library]
# Examples:
#   ./run_demo.sh           # Run all demos
#   ./run_demo.sh mml       # Run only MML demo
#   ./run_demo.sh eigen     # Run only Eigen demo

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BUILD_DIR="$SCRIPT_DIR/build/src"

declare -A demos=(
    ["armadillo"]="app_armadillo/Armadillo_DemoApp"
    ["blaze"]="app_blaze/Blaze_DemoApp"
    ["boost"]="app_boost/Boost_DemoApp"
    ["eigen"]="app_eigen/Eigen_DemoApp"
    ["gsl"]="app_gsl/GSL_DemoApp"
    ["mkl"]="app_mkl/MKL_DemoApp"
    ["mml"]="app_mml/MML_DemoApp"
)

run_demo() {
    local name="$1"
    local path="$2"
    local exe="$BUILD_DIR/$path"
    
    if [[ -x "$exe" ]]; then
        echo -e "\n========== ${name^^} Demo =========="
        "$exe"
    else
        echo "Error: $exe not found. Did you build the project?"
        return 1
    fi
}

if [[ -n "$1" ]]; then
    key="${1,,}"  # lowercase
    if [[ -v demos[$key] ]]; then
        run_demo "$key" "${demos[$key]}"
    else
        echo "Unknown library: $1"
        echo "Available: ${!demos[*]}"
        exit 1
    fi
else
    echo "Running all demo applications..."
    for name in $(echo "${!demos[@]}" | tr ' ' '\n' | sort); do
        run_demo "$name" "${demos[$name]}"
    done
fi
