#ifndef MatrixMethod_h
#define MatrixMethod_h

// ROOT classes
#include "TFile.h"
#include "TH2D.h"

// C++ classes
#include <string>
#include <vector>
#include <iostream>
#include <algorithm>

class MatrixMethod {
    private :
        
        TFile* fFile_fakeRate = nullptr;
        TFile* fFile_realRate = nullptr;

        TH2D* hHist_fakeRate = nullptr;
        TH2D* hHist_realRate = nullptr;

        std::string sFakeRateFile;
        std::string sRealRateFile;

        std::string sFakeRateHistName;
        std::string sRealRateHistName;

        Bool_t bIsInit = false;
        std::string sEra;

        Double_t GetRate(TH2D* hist, Double_t pt, Double_t abs_eta, const std::string& rateName);

    public :
                
        MatrixMethod(const std::string& era, const std::string& fakeRateFile, const std::string& realRateFile, const std::string& fakeRateHistName, const std::string& realRateHistName) :
            sEra(era), sFakeRateFile(fakeRateFile), sRealRateFile(realRateFile), sFakeRateHistName(fakeRateHistName), sRealRateHistName(realRateHistName) {};
        virtual ~MatrixMethod();

        void SetEra(const std::string& era) {sEra = era;}
        void SetFakeRateFile(const std::string& fakeRateFile) {sFakeRateFile = fakeRateFile;}
        void SetRealRateFile(const std::string& realRateFile) {sRealRateFile = realRateFile;}
        void SetFakeRateHistName(const std::string& fakeRateHistName) {sFakeRateHistName = fakeRateHistName;}
        void SetRealRateHistName(const std::string& realRateHistName) {sRealRateHistName = realRateHistName;}

        Bool_t IsInit() const {return bIsInit;}
        std::string GetEra() const {return sEra;}
        std::string GetFakeRateFile() const {return sFakeRateFile;}
        std::string GetRealRateFile() const {return sRealRateFile;}
        std::string GetFakeRateHistName() const {return sFakeRateHistName;}
        std::string GetRealRateHistName() const {return sRealRateHistName;}

        void Init();
        void Clear();
        void PrintInitInfo();

        Double_t GetFakeRate(Double_t pt, Double_t abs_eta);
        Double_t GetRealRate(Double_t pt, Double_t abs_eta);

        // Get martix method event weight for loose-not-tight muon
        Double_t GetMMWeight_LnT(Double_t pt, Double_t abs_eta);
        // Get martix method event weight for tight muon
        Double_t GetMMWeight_T(Double_t pt, Double_t abs_eta);
};

#endif