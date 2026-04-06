#pragma once

#include <array>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>

#include "TDirectory.h"
#include "TH1D.h"
#include "TH2D.h"

// Histogram triplet for charge categories:
// - Inclusive: always filled
// - Wp: filled if charge > 0
// - Wm: filled if charge < 0
//
// Design goals:
// - Keep event loop compact: one Fill(charge, ...) call
// - Keep ROOT output tidy: write into subdirectories "inclusive/", "Wp/", "Wm/"
// - Avoid manual bookkeeping of 3x hist pointers per observable

namespace HistQCat {
  enum class QCat : unsigned int { Inclusive = 0, Wp = 1, Wm = 2 };

  // Per-event (or per-scope) routing charge used by the Fill-proxy.
  // Thread-local to be safe if ROOT MT is used later.
  inline thread_local int gCurrentCharge = 0;

  inline void SetCurrentCharge(const int q) { gCurrentCharge = q; }
  inline int GetCurrentCharge() { return gCurrentCharge; }

  inline QCat FromCharge(const int q) {
    if (q > 0) return QCat::Wp;
    if (q < 0) return QCat::Wm;
    return QCat::Inclusive;  // "unknown" treated as inclusive-only fill
  }

  inline const char* DirName(const QCat c) {
    switch (c) {
      case QCat::Inclusive: return "inclusive";
      case QCat::Wp: return "Wp";
      case QCat::Wm: return "Wm";
    }
    return "inclusive";
  }

  inline TDirectory* GetOrMakeDir(TDirectory* base, const char* name) {
    if (!base) throw std::runtime_error("[Runtime Error] HistTriplet::GetOrMakeDir - base directory is null");
    TDirectory* d = base->GetDirectory(name);
    if (!d) d = base->mkdir(name);
    if (!d) throw std::runtime_error(std::string("[Runtime Error] HistTriplet::GetOrMakeDir - failed to mkdir: ") + name);
    return d;
  }
}  // namespace HistQCat

class H1Triplet {
public:
  H1Triplet() = default;
  H1Triplet(const H1Triplet&) = delete;
  H1Triplet& operator=(const H1Triplet&) = delete;
  H1Triplet(H1Triplet&&) = delete;
  H1Triplet& operator=(H1Triplet&&) = delete;

  // Fill proxy: preserves existing `hX->Fill(...)` call sites while routing
  // internally to inclusive/Wp/Wm based on HistQCat::GetCurrentCharge().
  class Proxy {
  public:
    explicit Proxy(H1Triplet* parent) : p_(parent) {}
    void Fill(const double x) { p_->Fill(HistQCat::GetCurrentCharge(), x, 1.0); }
    void Fill(const double x, const double w) { p_->Fill(HistQCat::GetCurrentCharge(), x, w); }
    void SetBinContent(const int bin, const double v) {
      if (!p_->h_[0]) return;
      p_->h_[0]->SetBinContent(bin, v);
    }
  private:
    H1Triplet* p_;
  };

  Proxy* operator->() { return &proxy_; }
  const Proxy* operator->() const { return &proxy_; }

  // Uniform binning
  void Book(const std::string& baseName, int nbins, double xlow, double xup) {
    Book(baseName, baseName, nbins, xlow, xup);
  }
  void Book(const std::string& baseName, const std::string& title, int nbins, double xlow, double xup) {
    baseName_ = baseName;
    title_ = title;
    h_[0] = std::unique_ptr<TH1D>(new TH1D((baseName + "__inc").c_str(), title.c_str(), nbins, xlow, xup));
    h_[1] = std::unique_ptr<TH1D>(new TH1D((baseName + "__Wp").c_str(),  title.c_str(), nbins, xlow, xup));
    h_[2] = std::unique_ptr<TH1D>(new TH1D((baseName + "__Wm").c_str(),  title.c_str(), nbins, xlow, xup));
    for (auto& hh : h_) hh->SetDirectory(nullptr);
    for (auto& hh : h_) hh->Sumw2();
  }

  // Variable binning
  void Book(const std::string& baseName, int nbins, const double* edges) {
    Book(baseName, baseName, nbins, edges);
  }
  void Book(const std::string& baseName, const std::string& title, int nbins, const double* edges) {
    if (!edges) throw std::runtime_error("[Runtime Error] H1Triplet::Book - edges pointer is null");
    baseName_ = baseName;
    title_ = title;
    h_[0] = std::unique_ptr<TH1D>(new TH1D((baseName + "__inc").c_str(), title.c_str(), nbins, edges));
    h_[1] = std::unique_ptr<TH1D>(new TH1D((baseName + "__Wp").c_str(),  title.c_str(), nbins, edges));
    h_[2] = std::unique_ptr<TH1D>(new TH1D((baseName + "__Wm").c_str(),  title.c_str(), nbins, edges));
    for (auto& hh : h_) hh->SetDirectory(nullptr);
    for (auto& hh : h_) hh->Sumw2();
  }

  // Fill inclusive always, plus the signed category if charge != 0.
  void Fill(const int charge, const double x, const double w = 1.0) {
    if (!h_[0]) return;
    h_[0]->Fill(x, w);
    if (charge > 0 && h_[1]) h_[1]->Fill(x, w);
    else if (charge < 0 && h_[2]) h_[2]->Fill(x, w);
  }

  void Write(TDirectory* out) const {
    if (!out) return;
    if (!h_[0]) return;
    WriteOne(out, HistQCat::QCat::Inclusive, h_[0].get());
    WriteOne(out, HistQCat::QCat::Wp,        h_[1].get());
    WriteOne(out, HistQCat::QCat::Wm,        h_[2].get());
  }

private:
  static void WriteOne(TDirectory* out, HistQCat::QCat cat, const TH1D* h) {
    if (!h) return;
    TDirectory* d = HistQCat::GetOrMakeDir(out, HistQCat::DirName(cat));
    d->cd();
    // Write with the base histogram name inside each directory.
    std::unique_ptr<TH1D> clone(static_cast<TH1D*>(h->Clone()));
    clone->SetName(cloneBaseNameFromInternalName_(h->GetName()).c_str());
    clone->Write();
  }

  // Internal names are "<base>__inc/Wp/Wm". Recover "<base>" for output naming.
  static std::string cloneBaseNameFromInternalName_(const std::string& internal) {
    const std::string delim = "__";
    const auto pos = internal.rfind(delim);
    if (pos == std::string::npos) return internal;
    return internal.substr(0, pos);
  }

  std::string baseName_;
  std::string title_;
  std::array<std::unique_ptr<TH1D>, 3> h_{};
  Proxy proxy_{this};
};

class H2Triplet {
public:
  H2Triplet() = default;
  H2Triplet(const H2Triplet&) = delete;
  H2Triplet& operator=(const H2Triplet&) = delete;
  H2Triplet(H2Triplet&&) = delete;
  H2Triplet& operator=(H2Triplet&&) = delete;

  class Proxy {
  public:
    explicit Proxy(H2Triplet* parent) : p_(parent) {}
    void Fill(const double x, const double y) { p_->Fill(HistQCat::GetCurrentCharge(), x, y, 1.0); }
    void Fill(const double x, const double y, const double w) { p_->Fill(HistQCat::GetCurrentCharge(), x, y, w); }
  private:
    H2Triplet* p_;
  };

  Proxy* operator->() { return &proxy_; }
  const Proxy* operator->() const { return &proxy_; }

  void Book(const std::string& baseName, int nx, double xlow, double xup, int ny, double ylow, double yup) {
    Book(baseName, baseName, nx, xlow, xup, ny, ylow, yup);
  }

  void Book(const std::string& baseName, const std::string& title,
            int nx, double xlow, double xup,
            int ny, double ylow, double yup) {
    baseName_ = baseName;
    title_ = title;
    h_[0] = std::unique_ptr<TH2D>(new TH2D((baseName + "__inc").c_str(), title.c_str(), nx, xlow, xup, ny, ylow, yup));
    h_[1] = std::unique_ptr<TH2D>(new TH2D((baseName + "__Wp").c_str(),  title.c_str(), nx, xlow, xup, ny, ylow, yup));
    h_[2] = std::unique_ptr<TH2D>(new TH2D((baseName + "__Wm").c_str(),  title.c_str(), nx, xlow, xup, ny, ylow, yup));
    for (auto& hh : h_) hh->SetDirectory(nullptr);
    for (auto& hh : h_) hh->Sumw2();
  }

  // Variable binning
  void Book(const std::string& baseName, int nx, const double* xedges, int ny, const double* yedges) {
    Book(baseName, baseName, nx, xedges, ny, yedges);
  }
  void Book(const std::string& baseName, const std::string& title,
            int nx, const double* xedges, int ny, const double* yedges) {
    if (!xedges) throw std::runtime_error("[Runtime Error] H2Triplet::Book - xedges pointer is null");
    if (!yedges) throw std::runtime_error("[Runtime Error] H2Triplet::Book - yedges pointer is null");
    baseName_ = baseName;
    title_ = title;
    h_[0] = std::unique_ptr<TH2D>(new TH2D((baseName + "__inc").c_str(), title.c_str(), nx, xedges, ny, yedges));
    h_[1] = std::unique_ptr<TH2D>(new TH2D((baseName + "__Wp").c_str(),  title.c_str(), nx, xedges, ny, yedges));
    h_[2] = std::unique_ptr<TH2D>(new TH2D((baseName + "__Wm").c_str(),  title.c_str(), nx, xedges, ny, yedges));
    for (auto& hh : h_) hh->SetDirectory(nullptr);
    for (auto& hh : h_) hh->Sumw2();
  }

  void Fill(const int charge, const double x, const double y, const double w = 1.0) {
    if (!h_[0]) return;
    h_[0]->Fill(x, y, w);
    if (charge > 0 && h_[1]) h_[1]->Fill(x, y, w);
    else if (charge < 0 && h_[2]) h_[2]->Fill(x, y, w);
  }

  void Write(TDirectory* out) const {
    if (!out) return;
    if (!h_[0]) return;
    WriteOne(out, HistQCat::QCat::Inclusive, h_[0].get());
    WriteOne(out, HistQCat::QCat::Wp,        h_[1].get());
    WriteOne(out, HistQCat::QCat::Wm,        h_[2].get());
  }

private:
  static void WriteOne(TDirectory* out, HistQCat::QCat cat, const TH2D* h) {
    if (!h) return;
    TDirectory* d = HistQCat::GetOrMakeDir(out, HistQCat::DirName(cat));
    d->cd();
    std::unique_ptr<TH2D> clone(static_cast<TH2D*>(h->Clone()));
    clone->SetName(cloneBaseNameFromInternalName_(h->GetName()).c_str());
    clone->Write();
  }

  static std::string cloneBaseNameFromInternalName_(const std::string& internal) {
    const std::string delim = "__";
    const auto pos = internal.rfind(delim);
    if (pos == std::string::npos) return internal;
    return internal.substr(0, pos);
  }

  std::string baseName_;
  std::string title_;
  std::array<std::unique_ptr<TH2D>, 3> h_{};
  Proxy proxy_{this};
};

