#!/bin/bash

# GReS directory
GRES_DIR="$(dirname "$(dirname "$(realpath "${BASH_SOURCE[0]}")")")"

# Check input arguments
if [ "$#" -ne 2 ]; then
    echo "Usage: GReSrun <simulation_directory> <simulation_name>"
    exit 1
fi

# Simulation parameters
SIM_DIR="$(realpath "$1")"
SIM_NAME="$2"
LOG_FILE="$SIM_DIR/$SIM_NAME.log"

# Check directories
if [ ! -d "$GRES_DIR" ] || [ ! -d "$SIM_DIR" ]; then
    echo "Error: Invalid GReS or simulation directory."
    exit 1
fi

# Run simulation in background
nohup bash -c '
    echo "Simulation: $3"
    echo "Start: $(date)"
    echo ""

    # Run MATLAB and measure execution time
    time matlab -nodisplay -nosplash -batch \
        "cd('\''$1'\''); initGReS; cd('\''$2'\''); $3;"

    STATUS=$?

    echo ""
    echo "End: $(date)"
    echo "Exit status: $STATUS"

    exit "$STATUS"

' _ "$GRES_DIR" "$SIM_DIR" "$SIM_NAME" \
    > "$LOG_FILE" 2>&1 < /dev/null &

# Execution information
echo "Simulation: $SIM_NAME"
echo "Process ID: $!"
echo "Log file: $LOG_FILE"