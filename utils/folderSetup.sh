#!/bin/bash

# Take folder path as input
folder_path="$1"

# Check if folder path is provided
if [ -z "$folder_path" ]; then
    echo "Please provide a folder path."
    exit 1
fi

# Define directories
data_dir="data/$folder_path"
results_dir="results/$folder_path"

# Check if directories exist, create them if they don't
if [ ! -d "$data_dir" ]; then
    mkdir -p "$data_dir"
    echo "Folder $data_dir created."
else
    echo "Folder $data_dir already exists."
fi

if [ ! -d "$results_dir" ]; then
    mkdir -p "$results_dir"
    echo "Folder $results_dir created."
else
    echo "Folder $results_dir already exists."
fi

