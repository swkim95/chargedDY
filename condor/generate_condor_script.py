import os
import sys
import argparse

# Function to generate condor scripts
# It takes base output directory and created sub-directories like this:
# base_output_directory/
# -- config_name/
# ---- era/
# ------ process_name/
# -------- exe_process_name.sh
# -------- condor_process_name.sub
# -------- log_condor/
# ---------- log/
# ---------- err/
# ---------- out/
# Config files are the primary knobs for runtime settings.
# List of era: 2016APV, 2016, 2017, 2018

def generate_python_scripts(process_name, base_output_directory, config_name, isMC, era, config_path):

        # Determine the full output directory path
        full_output_directory = os.path.join(base_output_directory, process_name)

        # Create the output directory for condor scripts if it doesn't exist
        os.makedirs(full_output_directory, exist_ok=True)

        # Create log directory structure
        log_condor_path = os.path.join(full_output_directory, "log_condor")
        os.makedirs(os.path.join(log_condor_path, "log"), exist_ok=True)
        os.makedirs(os.path.join(log_condor_path, "err"), exist_ok=True)
        os.makedirs(os.path.join(log_condor_path, "out"), exist_ok=True)

        # Define the shell script content without directory creation (pre-created at the Python level)
        exe_script_content = f'''#! /bin/bash

source /cvmfs/sft.cern.ch/lcg/views/LCG_107/x86_64-el9-gcc14-opt/setup.sh

cd /u/user/swkim/CMS/chargedDY_NanoAOD/highPt/test_codeUpdate_20260101/chargedDY/install

export INSTALL_DIR_PATH=$PWD

export PATH=$PATH:$INSTALL_DIR_PATH/lib
export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:$INSTALL_DIR_PATH/lib

./DYanalysis {config_path} ${{1}} {process_name} 0 {full_output_directory}/{process_name}_${{2}}.root
'''

        if isMC:
            exe_script_content = f'''#!/bin/bash
        
source /cvmfs/sft.cern.ch/lcg/views/LCG_107/x86_64-el9-gcc14-opt/setup.sh

cd /u/user/swkim/CMS/chargedDY_NanoAOD/highPt/test_codeUpdate_20260101/chargedDY/install    

export INSTALL_DIR_PATH=$PWD

export PATH=$PATH:$INSTALL_DIR_PATH/lib
export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:$INSTALL_DIR_PATH/lib

./DYanalysis {config_path} ${{1}} {process_name} 1 {full_output_directory}/{process_name}_${{2}}.root
'''
# +JobType="long"
# +JobType="heavy"

        sub_script_content = f'''universe = vanilla
executable = exe_{process_name}.sh

arguments = $(InputFileList) $(Process)
request_memory = 512 MB

+JobType="heavy"

should_transfer_files = YES
when_to_transfer_output = ON_EXIT

output = ./log_condor/out/o_$(Process).out
error  = ./log_condor/err/e_$(Process).err
log    = ./log_condor/log/l_$(Process).log

JobBatchName = {process_name}_{era}_{config_name}
queue InputFileList from /u/user/swkim/CMS/chargedDY_NanoAOD/highPt/test_codeUpdate_20260101/chargedDY/fileList/{era}/{process_name}.txt

'''

## Use this when some cluster is not available
## Blacklist cluster by using Requirements
#         sub_script_content = f'''universe = vanilla
# executable = exe_{process_name}.sh

# Requirements = (Machine =!= "cluster291.knu.ac.kr") && (TARGET.Arch == "X86_64") && (TARGET.OpSys == "LINUX") && (TARGET.HasFileTransfer)

# arguments = $(InputFileList) $(Process)
# request_memory = 512 MB

# should_transfer_files = YES
# when_to_transfer_output = ON_EXIT

# output = ./log_condor/out/o_$(Process).out
# error  = ./log_condor/err/e_$(Process).err
# log    = ./log_condor/log/l_$(Process).log

# JobBatchName = {process_name}_{era}_{config_name}
# queue InputFileList from /u/user/swkim/CMS/chargedDY_NanoAOD/highPt/chargedDY/fileList/{era}/{process_name}.txt

# '''
        # Create the full path for the new Python file
        script_full_path   = os.path.join(full_output_directory, f"exe_{process_name}.sh")
        script_full_path_2 = os.path.join(full_output_directory, f"condor_{process_name}.sub")

        # Write the content to the new Python file
        with open(script_full_path, 'w') as script_file:
            script_file.write(exe_script_content)
        print(f"Generated script: {script_full_path}")

        with open(script_full_path_2, 'w') as script_file:
            script_file.write(sub_script_content)
        print(f"Generated script: {script_full_path_2}")


# How to run:
# python3 generate_condor_script.py -o /path/to/output/dir
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Generate condor scripts for DYanalysis jobs")
    parser.add_argument("-o", "--base_output_directory", help="Base output directory")
    args = parser.parse_args()
    
    # Define the eras (we always iterate over these four)
    eras = ["2016APV", "2016", "2017", "2018"]
    
    configurations = {
        # "noCorrection": {
        #     "2016APV": "../config/noCorrection_2016APV.yaml",
        #     "2016": "../config/noCorrection_2016.yaml",
        #     "2017": "../config/noCorrection_2017.yaml",
        #     "2018": "../config/noCorrection_2018.yaml",
        # },
        # "PU": {
        #     "2016APV": "../config/PU_2016APV.yaml",
        #     "2016": "../config/PU_2016.yaml",
        #     "2017": "../config/PU_2017.yaml",
        #     "2018": "../config/PU_2018.yaml",
        # },
        # "L1": {
        #     "2016APV": "../config/L1_2016APV.yaml",
        #     "2016": "../config/L1_2016.yaml",
        #     "2017": "../config/L1_2017.yaml",
        #     "2018": "../config/L1_2018.yaml",
        # },
        # "Smear": {
        #     "2016APV": "../config/Smear_2016APV.yaml",
        #     "2016": "../config/Smear_2016.yaml",
        #     "2017": "../config/Smear_2017.yaml",
        #     "2018": "../config/Smear_2018.yaml",
        # },
        # "Reco": {
        #     "2016APV": "../config/Reco_2016APV.yaml",
        #     "2016": "../config/Reco_2016.yaml",
        #     "2017": "../config/Reco_2017.yaml",
        #     "2018": "../config/Reco_2018.yaml",
        # },
        # "ID": {
        #     "2016APV": "../config/ID_2016APV.yaml",
        #     "2016": "../config/ID_2016.yaml",
        #     "2017": "../config/ID_2017.yaml",
        #     "2018": "../config/ID_2018.yaml",
        # },
        # "Iso": {
        #     "2016APV": "../config/Iso_2016APV.yaml",
        #     "2016": "../config/Iso_2016.yaml",
        #     "2017": "../config/Iso_2017.yaml",
        #     "2018": "../config/Iso_2018.yaml",
        # },
        # "Trig": { -> Same as noBveto!!!
        #     "2016APV": "../config/Trig_2016APV.yaml",
        #     "2016": "../config/Trig_2016.yaml",
        #     "2017": "../config/Trig_2017.yaml",
        #     "2018": "../config/Trig_2018.yaml",
        # },
        # "noBveto": {
        #     "2016APV": "../config/noBveto_2016APV.yaml",
        #     "2016": "../config/noBveto_2016.yaml",
        #     "2017": "../config/noBveto_2017.yaml",
        #     "2018": "../config/noBveto_2018.yaml",
        # },
        # "withBveto": {
        #     "2016APV": "../config/withBveto_2016APV.yaml",
        #     "2016": "../config/withBveto_2016.yaml",
        #     "2017": "../config/withBveto_2017.yaml",
        #     "2018": "../config/withBveto_2018.yaml",
        # },
        # "withBveto_BtagSF": {
        #     "2016APV": "../config/withBveto_BtagSF_2016APV.yaml",
        #     "2016": "../config/withBveto_BtagSF_2016.yaml",
        #     "2017": "../config/withBveto_BtagSF_2017.yaml",
        #     "2018": "../config/withBveto_BtagSF_2018.yaml",
        # },
        # "withJetPUIDCut": {
        #     "2016APV": "../config/withJetPUIDCut_2016APV.yaml",
        #     "2016": "../config/withJetPUIDCut_2016.yaml",
        #     "2017": "../config/withJetPUIDCut_2017.yaml",
        #     "2018": "../config/withJetPUIDCut_2018.yaml",
        # },
        # "withJetPUIDCut_PUIDSF": {
        #     "2016APV": "../config/withJetPUIDCut_PUIDSF_2016APV.yaml",
        #     "2016": "../config/withJetPUIDCut_PUIDSF_2016.yaml",
        #     "2017": "../config/withJetPUIDCut_PUIDSF_2017.yaml",
        #     "2018": "../config/withJetPUIDCut_PUIDSF_2018.yaml",
        # },
        # "tightTrkIso_allCorr": { # with tight Trk Iso + b veto + all correction
        #     "2016APV": "../config/tightTrkIso_allCorr_2016APV.yaml",
        #     "2016": "../config/tightTrkIso_allCorr_2016.yaml",
        #     "2017": "../config/tightTrkIso_allCorr_2017.yaml",
        #     "2018": "../config/tightTrkIso_allCorr_2018.yaml",
        # },
        # "tightTrkIso_allCorr_METCut": { # with tight Trk Iso + b veto + all correction
        #     "2016APV": "../config/tightTrkIso_allCorr_METCut_2016APV.yaml",
        #     "2016": "../config/tightTrkIso_allCorr_METCut_2016.yaml",
        #     "2017": "../config/tightTrkIso_allCorr_METCut_2017.yaml",
        #     "2018": "../config/tightTrkIso_allCorr_METCut_2018.yaml",
        # },
        # "tightTrkIso_allCorr_METCut_matrixMethod": { # with tight Trk Iso + b veto + all correction
        #     "2016APV": "../config/tightTrkIso_allCorr_METCut_matrixMethod_2016APV.yaml",
        #     "2016": "../config/tightTrkIso_allCorr_METCut_matrixMethod_2016.yaml",
        #     "2017": "../config/tightTrkIso_allCorr_METCut_matrixMethod_2017.yaml",
        #     "2018": "../config/tightTrkIso_allCorr_METCut_matrixMethod_2018.yaml",
        # },
        "tightTrkIso_allCorr_METCut_matrixMethod_ClosureTest": { # with tight Trk Iso + b veto + all correction
            "2016APV": "../config/tightTrkIso_allCorr_METCut_matrixMethod_ClosureTest_2016APV.yaml",
            "2016": "../config/tightTrkIso_allCorr_METCut_matrixMethod_ClosureTest_2016.yaml",
            "2017": "../config/tightTrkIso_allCorr_METCut_matrixMethod_ClosureTest_2017.yaml",
            "2018": "../config/tightTrkIso_allCorr_METCut_matrixMethod_ClosureTest_2018.yaml",
        },
        # "fakeRate_loose": { # fake region, with loose muon selection (only require ID)
        #     "2016APV": "../config/fakeRate_loose_2016APV.yaml",
        #     "2016": "../config/fakeRate_loose_2016.yaml",
        #     "2017": "../config/fakeRate_loose_2017.yaml",
        #     "2018": "../config/fakeRate_loose_2018.yaml",
        # },
        # "fakeRate_tight": { # fake region, with tight muon selection (require ID + Iso)
        #     "2016APV": "../config/fakeRate_tight_2016APV.yaml",
        #     "2016": "../config/fakeRate_tight_2016.yaml",
        #     "2017": "../config/fakeRate_tight_2017.yaml",
        #     "2018": "../config/fakeRate_tight_2018.yaml",
        # },
        # "realRate_loose": { # real region, with loose muon selection (only require ID)
        #     "2016APV": "../config/realRate_loose_2016APV.yaml",
        #     "2016": "../config/realRate_loose_2016.yaml",
        #     "2017": "../config/realRate_loose_2017.yaml",
        #     "2018": "../config/realRate_loose_2018.yaml",
        # },
        # "realRate_tight": { # real region, with tight muon selection (require ID + Iso)
        #     "2016APV": "../config/realRate_tight_2016APV.yaml",
        #     "2016": "../config/realRate_tight_2016.yaml",
        #     "2017": "../config/realRate_tight_2017.yaml",
        #     "2018": "../config/realRate_tight_2018.yaml",
        # },
    }
    
    for config_name, era_configs in configurations.items():
        config_output_directory = os.path.join(args.base_output_directory, config_name)
        os.makedirs(config_output_directory, exist_ok=True)
        
        for era in eras:
            if era not in era_configs:
                print(f"No config path for era {era}. Skipping.")
                continue
            config_path = era_configs[era]
            era_output_directory = os.path.join(config_output_directory, era)
            os.makedirs(era_output_directory, exist_ok=True)
            
            # Construct list file path for this era.
            list_file = os.path.join("/u/user/swkim/CMS/chargedDY_NanoAOD/highPt/test_codeUpdate_20260101/chargedDY/fileList", f"list_{era}.txt")
            if not os.path.exists(list_file):
                print(f"List file {list_file} does not exist. Skipping era {era}.")
                continue
            with open(list_file, "r") as f:
                processes = [line.strip() for line in f if line.strip()]

            for process in processes:
                # Auto-detect isMC flag if desired.
                isMC = 0 if "SingleMuon" in process else 1
                generate_python_scripts(process, era_output_directory, config_name, isMC, era, config_path)
