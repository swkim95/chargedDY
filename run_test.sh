#! /bin/bash

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

echo ${SCRIPT_DIR}
source "${SCRIPT_DIR}/setEnv.sh"
cd "${SCRIPT_DIR}/install"


# ./DY analysis <config.yaml> <fileList> <processName> <isMC> <output.root>
echo "Running WJetsToLNu test..."
# ./DYanalysis ../config/testConfig_2018.yaml ../test/WJetsToLNu_2018_for_test.txt WJetsToLNu 1 ../test/Test_W.root
./DYanalysis ../config/testConfig_2016.yaml ../test/WJetsToLNu_2016_for_test.txt WJetsToLNu 1 ../test/Test_W.root
# test boosted W
# ./DYanalysis ../config/testConfig_2016.yaml ../test/2016_WJetsToLNu_HT-200To400_ext1-v3_0.txt WJetsToLNu_HT-200To400_ext1 1 ../test/Test_W.root
# ./DYanalysis ../config/testConfig_2018.yaml ../test/2018_WJetsToLNu_HT-400To600_ext1-v3_0.txt WJetsToLNu_HT-200To400_ext1 1 ../test/Test_W.root
./DYanalysis ../config/testConfig_2016.yaml ../test/2016_WJetsToLNu_HT2500ToInf_ext2-v3_0.txt WJetsToLNu_HT-2500ToInf_ext2 1 ../test/Test_W.root
./DYanalysis ../config/testConfig_2018.yaml ../test/2018_WJetsToLNu_HT2500ToInf_ext2-v3_0.txt WJetsToLNu_HT-2500ToInf_ext2 1 ../test/Test_W.root



echo "Running DYJetsToLL_M-50 test..."
./DYanalysis ../config/testConfig_2018.yaml ../test/DYJetsToMuMu_M-50_H2ErratumFix_PDFExt_2018_for_test.txt DYJetToMuMu_M-50 1 ../test/Test_DY.root
./DYanalysis ../config/testConfig_2018.yaml ../test/DYJetsToMuMu_M-10to50_v1_0.txt DYJetToMuMu_M-10to50 1 ../test/Test_DY_10to50.root
./DYanalysis ../config/testConfig_2018.yaml ../test/DYJetsToMuMu_M-100to200_0.txt DYJetToMuMu_M-100to200 1 ../test/Test_DY_100to200.root
./DYanalysis ../config/testConfig_2018.yaml ../test/DYJetsToMuMu_M-200to400_0.txt DYJetToMuMu_M-200to400 1 ../test/Test_DY_200to400.root
./DYanalysis ../config/testConfig_2018.yaml ../test/DYJetsToMuMu_M-400to500_0.txt DYJetToMuMu_M-400to500 1 ../test/Test_DY_400to500.root
./DYanalysis ../config/testConfig_2018.yaml ../test/DYJetsToMuMu_M-500to700_0.txt DYJetToMuMu_M-500to700 1 ../test/Test_DY_500to700.root
./DYanalysis ../config/testConfig_2018.yaml ../test/DYJetsToMuMu_M-1000to1500_0.txt DYJetToMuMu_M-1000to1500 1 ../test/Test_DY_1000to1500.root


echo "Running TTToSemiLeptonic test..."
./DYanalysis ../config/testConfig_2018.yaml ../test/TTToSemiLeptonic_2018_for_test.txt TTToSemiLeptonic 1 ../test/Test_TT.root
# ./DYanalysis ../config/allCorrection_2018.yaml ../test/TTToSemiLeptonic_2018_for_test.txt TTToSemiLeptonic 1 ../test/Test_TT.root

echo "Running 2018 Data test..."
./DYanalysis ../config/testConfig_2018.yaml ../test/SingleMuon_Run2018B_0.txt SingleMuon_Run2018B 0 ../test/Test_Data.root
