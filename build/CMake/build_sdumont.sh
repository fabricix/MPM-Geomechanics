#!/bin/bash
set -e

module purge
module load gcc/15.2.0_sequana
module load cmake/4.3.1_sequana

if [ "$1" == "clean" ]; then
    echo "Cleaning build/ directory..."
    rm -rf build
fi

chmod +x cmake_build.bash
./cmake_build.bash