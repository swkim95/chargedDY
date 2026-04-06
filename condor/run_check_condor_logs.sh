#!/bin/bash

for i in ../analysis/20260212_Result_after_fixing_GenEvtWeight/*; 
do 
    python3 check_condor_logs.py "$i" | tee "${i}_log.txt"; 
done