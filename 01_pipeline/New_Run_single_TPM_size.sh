#!/bin/bash

# loop over all folders in the current directory whose names start with "GSE"
for dir in GSE*/; do
    echo "Checking directory: $dir"

    # only process folders that contain single_Ecoli.sh
    if [ ! -f "$dir/single_Ecoli.sh" ]; then
        echo "Skipping $dir (no single_Ecoli.sh found)"
        continue
    fi

    # initialise the run flag
    run_script=false

    # check whether TPM.txt exists
    if [ -f "$dir/TPM.txt" ]; then
        # get the size of TPM.txt (in bytes)
        file_size=$(stat -c %s "$dir/TPM.txt")

        # run the script if the file is smaller than 1 MB (1048576 bytes)
        if [ "$file_size" -lt 1048576 ]; then
            echo "TPM.txt in $dir is smaller than 1MB ($((file_size / 1024)) KB), executing script."
            run_script=true
        else
            echo "Skipping $dir (TPM.txt is larger than or equal to 1MB: $((file_size / 1024)) KB)"
        fi
    else
        echo "No TPM.txt found in $dir, executing script."
        run_script=true
    fi

    # run the script only when the condition holds
    if [ "$run_script" = true ]; then
        # change into the GSE folder
        cd "$dir" || { echo "Failed to enter $dir"; continue; }

        # run single_Ecoli.sh
        echo "Executing $dir/single_Ecoli.sh"
        bash "single_Ecoli.sh"
        echo "$dir/single_Ecoli.sh completed."

        # go back to the parent folder
        cd .. || { echo "Failed to return to parent directory"; exit 1; }
        
        echo "Finished processing: $dir"
    fi
done

echo "All scripts executed."