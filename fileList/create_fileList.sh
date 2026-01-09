#! /bin/bash

# Create file list for chargedDY analysis

# List of era: 2016APV, 2016, 2017, 2018

for i in {2016APV,2016,2017,2018}
do
    echo "Creating file list for ${i}..."
    cd $i
    rm *.txt
    for j in *
    do
        ls $PWD/$j/* >> $j.txt
    done
    cd ..
done
