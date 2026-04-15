#include "DYanalyzer.h"
#include "Config.h"

#include <iostream>
#include <string>
#include <cstdlib>

int main(int argc, char* argv[]) {
    // New mode: read everything from a YAML config.
    // Era-wide config mode (recommended for condor):
    // Usage: ./DYanalysis <config.yaml> <Input file list> <Process name> <IsMC> <Output file name>
    if (argc == 6) {
        const std::string cfgPath = argv[1];
        Config config(cfgPath);
        config.Init();

        // Job-specific args (vary per condor job)
        const std::string sInputFileList = argv[2];
        const std::string sProcessName = argv[3];
        const bool bIsMC = std::stoi(argv[4]);
        const std::string sOutputFileName = argv[5];

        std::cout << "---------------------------------------------------------" << std::endl;
        std::cout << "[Info] Main.cc - Start DY analysis" << std::endl;
        std::cout << "[Info] Main.cc - Using Config file: " << cfgPath << std::endl;
        std::cout << "[Info] Main.cc - Input file list: " << sInputFileList << std::endl;
        std::cout << "[Info] Main.cc - Process name: " << sProcessName << std::endl;
        std::cout << "[Info] Main.cc - IsMC: " << bIsMC << std::endl;
        std::cout << "[Info] Main.cc - Output file name: " << sOutputFileName << std::endl;
        std::cout << "---------------------------------------------------------" << std::endl;

        // Print parsed YAML config (like other Init/PrintInitInfo blocks)
        config.Print();

        DYanalyzer analyzer(sInputFileList, sProcessName, &config, bIsMC);
        analyzer.Init();
        if (config.DoMatrixMethod()) analyzer.MatrixMethod();
        else if (config.DoMatrixMethod_ClosureTest()) analyzer.MatrixMethod_ClosureTest();
        else analyzer.Analyze();

        TFile* f_output = TFile::Open(sOutputFileName.c_str(), "RECREATE");
        f_output->cd();
        analyzer.WriteHistograms(f_output);
        f_output->Close();

        std::cout << "---------------------------------------------------------" << std::endl;
        std::cout << "[Info] Main.cc - DY analysis is finished" << std::endl;
        std::cout << "[Info] Main.cc - Output file is saved as " << sOutputFileName << std::endl;
        std::cout << "---------------------------------------------------------" << std::endl;

        return 0;
    }
    else {
        std::cout << "[Error] Main.cc - Invalid number of arguments" << std::endl;
        std::cout << "[Error] Main.cc - Usage: ./DYanalysis <config.yaml> <Input file list> <Process name> <IsMC> <Output file name>" << std::endl;
        return 1;
    }
}