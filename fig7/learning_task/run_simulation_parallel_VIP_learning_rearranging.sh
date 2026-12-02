#!/bin/bash

# Resolve paths relative to this script so it can be run from any working directory
script_dir="$(cd "$(dirname "$0")" && pwd)"

# Read the parameter values from the txt file
parameter_file="$script_dir/parameters_VIP_task_learning_rearranging.txt"
#parameter_file="$script_dir/parameters_SST_task_learning.txt"

# Define the function to execute the Julia script
run_simulation() {
    parameter=$1
    nice julia --project="$script_dir/../.." "$script_dir/modulation_start_bash_learning_rearranging.jl" "$parameter"
}

# Set the time to wait (in seconds) after each process
wait_time=7
wait_time_full_ram=1800

# Set the RAM threshold (in megabytes) that will remain free
ram_threshold=70000

# Function to check available RAM in megabytes
get_available_ram() {
    available_ram=$(free -m | awk 'NR==2 {print $7}')
    echo "$available_ram"
}

# Read the parameter values line by line from the file
while IFS= read -r parameter; do
    # Skip empty lines or lines starting with a comment character
    if [[ -z "$parameter" || "$parameter" =~ ^[[:space:]]*# ]]; then
        continue
    fi

    # Run the simulation
    run_simulation "$parameter" &

    # Sleep for the specified wait time after running each process
    sleep "$wait_time"

    # Check available RAM
    available_ram=$(get_available_ram)

    # Check if available RAM is below the threshold
    while ((available_ram < ram_threshold)); do
        echo "Available RAM ($available_ram MB) below threshold. Waiting for processes to finish."
        sleep "$wait_time_full_ram"
        available_ram=$(get_available_ram)
    done

done < "$parameter_file"

# Wait for all remaining background processes to finish
wait



