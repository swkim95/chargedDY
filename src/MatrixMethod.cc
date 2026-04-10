#include "MatrixMethod.h"

MatrixMethod::~MatrixMethod() {
    Clear();
}

void MatrixMethod::Init() {
    if (bIsInit) {
        std::cerr << "[Warning] MatrixMethod::Init() - MatrixMethod is already initialized" << std::endl;
        return;
    }

    // Open files
    fFile_fakeRate = new TFile(sFakeRateFile.c_str(), "READ");
    fFile_realRate = new TFile(sRealRateFile.c_str(), "READ");

    // Get histograms
    hHist_fakeRate = (TH2D*) fFile_fakeRate->Get(sFakeRateHistName.c_str());
    hHist_realRate = (TH2D*) fFile_realRate->Get(sRealRateHistName.c_str());

    PrintInitInfo();

    bIsInit = true;
}

void MatrixMethod::Clear() {
    // Histograms retrieved via TFile::Get() are owned by the TFile.
    // Closing/deleting the file also deletes them, so only null out the pointers.
    hHist_fakeRate = nullptr;
    hHist_realRate = nullptr;
    if (fFile_fakeRate) { fFile_fakeRate->Close(); delete fFile_fakeRate; fFile_fakeRate = nullptr; }
    if (fFile_realRate) { fFile_realRate->Close(); delete fFile_realRate; fFile_realRate = nullptr; }
    bIsInit = false;
}

void MatrixMethod::PrintInitInfo() {
    std::cout << "----------------------------------------------------------" << std::endl;
    std::cout << "[Info] MatrixMethod::PrintInitInfo() - MatrixMethod initialized" << std::endl;
    std::cout << "[Info] MatrixMethod::PrintInitInfo() - Fake Rate File: " << sFakeRateFile << std::endl;
    std::cout << "[Info] MatrixMethod::PrintInitInfo() - Real Rate File: " << sRealRateFile << std::endl;
    std::cout << "[Info] MatrixMethod::PrintInitInfo() - Fake Rate Histogram Name: " << sFakeRateHistName << std::endl;
    std::cout << "[Info] MatrixMethod::PrintInitInfo() - Real Rate Histogram Name: " << sRealRateHistName << std::endl;
    std::cout << "[Info] MatrixMethod::PrintInitInfo() - Era: " << sEra << std::endl;
    std::cout << "----------------------------------------------------------" << std::endl;
}

Double_t MatrixMethod::GetFakeRate(Double_t pt, Double_t abs_eta) {
    return GetRate(hHist_fakeRate, pt, abs_eta, "FakeRate");
}

Double_t MatrixMethod::GetRealRate(Double_t pt, Double_t abs_eta) {
    return GetRate(hHist_realRate, pt, abs_eta, "RealRate");
}

Double_t MatrixMethod::GetRate(TH2D* hist, Double_t pt, Double_t abs_eta, const std::string& rateName) {
    TAxis* xAxis = hist->GetXaxis(); // x-axis is muon |eta|
    TAxis* yAxis = hist->GetYaxis(); // y-axis is muon pT

    Double_t pt_clamped = pt;
    Double_t eta_clamped = abs_eta;
    Bool_t clamped = false;

    if (pt < yAxis->GetXmin()) {
        pt_clamped = yAxis->GetBinCenter(1);
        clamped = true;
    } else if (pt >= yAxis->GetXmax()) {
        pt_clamped = yAxis->GetBinCenter(yAxis->GetNbins());
        clamped = true;
    }

    if (abs_eta < xAxis->GetXmin()) {
        eta_clamped = xAxis->GetBinCenter(1);
        clamped = true;
    } else if (abs_eta >= xAxis->GetXmax()) {
        eta_clamped = xAxis->GetBinCenter(xAxis->GetNbins());
        clamped = true;
    }

    if (clamped) {
        std::cerr << "[Warning] MatrixMethod::Get" << rateName
                  << "() - Input out of histogram range: pT=" << pt << ", |eta|=" << abs_eta
                  << " (valid range: pT [" << yAxis->GetXmin() << ", " << yAxis->GetXmax() << ")"
                  << ", |eta| [" << xAxis->GetXmin() << ", " << xAxis->GetXmax() << "))"
                  << " -> Using edge bin value. Please check!" << std::endl;
    }

    return hist->GetBinContent(hist->FindBin(eta_clamped, pt_clamped)); // x-axis is |eta|, y-axis is pT
}

Double_t MatrixMethod::GetMMWeight_LnT(Double_t pt, Double_t abs_eta) {
    Double_t fakeRate = GetRate(hHist_fakeRate, pt, abs_eta, "FakeRate");
    Double_t realRate = GetRate(hHist_realRate, pt, abs_eta, "RealRate");

    // This can't happen as realRate >> fakeRate for all bins, but just in case
    if (realRate == fakeRate) {
        std::cerr << "[Warning] MatrixMethod::GetMMWeight_LnT() - Real rate is equal to fake rate: " << realRate << " = " << fakeRate << std::endl;
        std::cerr << "[Warning] MatrixMethod::GetMMWeight_LnT() - Returning 0.0" << std::endl;
        std::cerr << "[Warning] MatrixMethod::GetMMWeight_LnT() - Muon pT : " << pt << ", |eta| : " << abs_eta << std::endl;
        return 0.0;
    }

    return (fakeRate * realRate) / (realRate - fakeRate);
}

Double_t MatrixMethod::GetMMWeight_T(Double_t pt, Double_t abs_eta) {
    Double_t fakeRate = GetRate(hHist_fakeRate, pt, abs_eta, "FakeRate");
    Double_t realRate = GetRate(hHist_realRate, pt, abs_eta, "RealRate");

    // This can't happen as realRate >> fakeRate for all bins, but just in case
    if (realRate == fakeRate) {
        std::cerr << "[Warning] MatrixMethod::GetMMWeight_T() - Real rate is equal to fake rate: " << realRate << " = " << fakeRate << std::endl;
        std::cerr << "[Warning] MatrixMethod::GetMMWeight_T() - Returning 0.0" << std::endl;
        std::cerr << "[Warning] MatrixMethod::GetMMWeight_T() - Muon pT : " << pt << ", |eta| : " << abs_eta << std::endl;
        return 0.0;
    }

    return (fakeRate * (realRate - 1)) / (realRate - fakeRate);
}