#!/bin/bash

echo "=== Active jobs in Slurm ==="
squeue -u "$USER"

LATEST_LOG=$(ls -t logs/*.out 2>/dev/null | head -n 1)
if [ -n "$LATEST_LOG" ]; then
    echo ""
    echo "=== Following output: $LATEST_LOG (Press Ctrl+C to exit) ==="
    tail -f "$LATEST_LOG"
else
    echo "No .out log files found in logs/."
fi