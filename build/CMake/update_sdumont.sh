#!/bin/bash
set -e

REPO_ROOT=$(git rev-parse --show-toplevel)
CURRENT_BRANCH=$(git rev-parse --abbrev-ref HEAD)

echo "=== Updating repository (branch: ${CURRENT_BRANCH}) ==="
git -C "$REPO_ROOT" pull --ff-only

echo ""
echo "=== Building MPM-Geomechanics ==="
./build_sdumont.sh "$1"

if [ -f "./MPM-Geomechanics-Tests" ]; then
    echo ""
    echo "=== Running unit tests ==="
    ./MPM-Geomechanics-Tests
fi

echo ""
echo "Update and build completed successfully."
