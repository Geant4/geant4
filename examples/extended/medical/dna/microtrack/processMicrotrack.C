// processMicrotrack.C
//
// Post-processing of the microtrack.root output file.
//
// The Geant4 analysis manager stores the microdosimetric histograms as raw
// weighted counts per bin. Because the binning is logarithmic, those counts
// are not proportional to the underlying probability density: the growing bin
// width distorts the shape. This macro turns them into the distributions their
// names stand for and then labels the axes accordingly.
//
// Usage, from the directory holding the output file:
//
//   root -l 'processMicrotrack.C("microtrack.root")'
//
// The file is edited in place. A marker object is written into it, so running
// the macro twice does not normalize the histograms twice. When several runs
// are to be combined, merge them with hadd BEFORE running this macro.

#include <TAxis.h>
#include <TCanvas.h>
#include <TDirectory.h>
#include <TError.h>
#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TNamed.h>
#include <TROOT.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <map>
#include <string>
#include <tuple>
#include <vector>

namespace {

// Marker object written into the file once its histograms are normalized.
const char* const kNormMarker = "microtrackNormalization";

// A microdosimetric family: the frequency distribution f(x) together with its
// first and second moment-weighted companions, filled event by event with the
// weights w, x*w and x^2*w respectively (see TrackerSD::EndOfEvent).
struct Family {
  const char* fx;      // filled with w      -> f(x)
  const char* xfx;     // filled with x*w    -> x f(x)
  const char* x2fx;    // filled with x^2*w  -> x^2 f(x)
  const char* symbol;  // for the summary printout
  const char* unit;    // for the summary printout
};

const std::vector<Family> kFamilies = {
  {"fe", "efe", "e2fe", "varepsilon_1", "keV"},
  {"fy", "yfy", "y2fy", "y", "keV/um"},
  {"fz", "zfz", "z2fz", "z_1", "Gy"},
};

// Normalize one family in place: divide by the bin width and by the total
// weight of f(x), so that Int f(x) dx = 1, Int x f(x) dx = x_F and
// Int x^2 f(x) dx = x_F * x_D. The three histograms share one single
// normalization constant, taken from f(x); scaling each one to its own area
// would break the relation between them.
bool normalizeFamily(TFile& file, const Family& fam)
{
  TH1* fx = file.Get<TH1>(fam.fx);
  if (!fx) {
    Warning("processMicrotrack", "Histogram '%s' not found, family skipped",
            fam.fx);
    return false;
  }

  const Double_t norm = fx->Integral();
  if (norm <= 0.) {
    Warning("processMicrotrack", "Histogram '%s' is empty, family skipped",
            fam.fx);
    return false;
  }

  // Weight falling outside the booked range cannot be drawn as a density and
  // is left out of the normalization; warn when it is not negligible.
  const Double_t outOfRange =
    fx->GetBinContent(0) + fx->GetBinContent(fx->GetNbinsX() + 1);
  if (outOfRange > 1.e-6 * norm) {
    Warning("processMicrotrack",
            "%.3g%% of the weight of '%s' lies outside the histogram range",
            100. * outOfRange / norm, fam.fx);
  }

  TH1* xfx = file.Get<TH1>(fam.xfx);
  TH1* x2fx = file.Get<TH1>(fam.x2fx);
  if (!xfx || !x2fx) {
    Warning("processMicrotrack",
            "'%s' and/or '%s' not found, only '%s' will be normalized",
            fam.xfx, fam.x2fx, fam.fx);
  }

  for (TH1* h : {fx, xfx, x2fx}) {
    if (!h) continue;
    h->Scale(1. / norm, "width");  // divide by total weight and by bin width
    h->Write("", TObject::kOverwrite);
  }

  // Frequency- and dose-mean values, for comparison with the ones printed by
  // RunAction::EndOfRunAction at the end of the run.
  if (xfx && x2fx) {
    const Double_t xF = xfx->Integral("width");
    const Double_t xD = (xF > 0.) ? x2fx->Integral("width") / xF : 0.;
    Printf("    %-14s x_F = %11.4g %-7s x_D = %11.4g %s", fam.symbol, xF,
           fam.unit, xD, fam.unit);
  }

  return true;
}

// Log scale in ROOT is a property of the pad, not of the histogram: there is
// no place in a TH1 to record "draw me in log". To have the file open with
// sensible scales, a TCanvas per histogram is stored in a 'plots' directory,
// with the scales already set. Double-clicking one of them in a TBrowser shows
// the histogram as it is meant to be read.
struct Plot {
  const char* hist;
  Bool_t logx;
  Bool_t logy;
  Bool_t stats;  // see below: meaningless for the normalized distributions
  const char* option;
};

const std::vector<Plot> kPlots = {
  // The distributions use logarithmic binning, hence the log x axis; the
  // frequency distributions span several decades and get a log y axis too.
  {"fe", kTRUE, kTRUE, kFALSE, "hist"},
  {"efe", kTRUE, kFALSE, kFALSE, "hist"},
  {"e2fe", kTRUE, kFALSE, kFALSE, "hist"},
  {"fy", kTRUE, kTRUE, kFALSE, "hist"},
  {"yfy", kTRUE, kFALSE, kFALSE, "hist"},
  {"y2fy", kTRUE, kFALSE, kFALSE, "hist"},
  {"fz", kTRUE, kTRUE, kFALSE, "hist"},
  {"zfz", kTRUE, kFALSE, kFALSE, "hist"},
  {"z2fz", kTRUE, kFALSE, kFALSE, "hist"},
  // Both axes of the 2D histogram are logarithmically binned.
  {"Nsite_vs_e", kTRUE, kTRUE, kTRUE, "colz"},
  // Counters use linear binning.
  {"Nsel", kFALSE, kFALSE, kTRUE, "hist"},
  {"Nsite", kFALSE, kFALSE, kTRUE, "hist"},
  {"Nint", kFALSE, kFALSE, kTRUE, "hist"},
  {"KinE_in", kFALSE, kFALSE, kTRUE, "hist"},
  {"KinE_out", kFALSE, kFALSE, kTRUE, "hist"},
};

// Restrict the drawn range to the populated part of the axes. The energy
// histograms are booked over eight decades, most of them empty, and the
// structure would otherwise be a few pixels wide.
void zoomToContent(TH1* h)
{
  const Int_t nx = h->GetNbinsX();
  const Int_t ny = h->GetNbinsY();  // 1 for a TH1
  Int_t fx = 0, lx = 0, fy = 0, ly = 0;

  for (Int_t ix = 1; ix <= nx; ++ix) {
    for (Int_t iy = 1; iy <= ny; ++iy) {
      if (h->GetBinContent(ix, iy) == 0.) continue;
      if (!fx || ix < fx) fx = ix;
      if (ix > lx) lx = ix;
      if (!fy || iy < fy) fy = iy;
      if (iy > ly) ly = iy;
    }
  }
  if (!fx) return;  // empty histogram, leave it alone

  const Int_t mx = std::max(5, (lx - fx) / 10);
  h->GetXaxis()->SetRange(std::max(1, fx - mx), std::min(nx, lx + mx));
  if (ny > 1) {
    const Int_t my = std::max(5, (ly - fy) / 10);
    h->GetYaxis()->SetRange(std::max(1, fy - my), std::min(ny, ly + my));
  }
}

}  // namespace

void processMicrotrack(const char* filename = "microtrack.root")
{
  // TFile would happily create the file in UPDATE mode: check it first, so
  // that a mistyped name is reported instead of silently making an empty one.
  if (gSystem->AccessPathName(filename)) {
    Error("processMicrotrack", "File %s does not exist", filename);
    return;
  }

  TFile file(filename, "UPDATE");
  if (file.IsZombie()) {
    Error("processMicrotrack", "Cannot open file %s", filename);
    return;
  }

  // 1) Normalize the microdosimetric distributions, once and only once
  if (file.Get<TNamed>(kNormMarker)) {
    Info("processMicrotrack",
         "'%s' has already been normalized, that step is skipped "
         "(remove the '%s' object from the file to force it again)",
         filename, kNormMarker);

    // A file carrying the marker must have distributions of unit area. If it
    // does not, normalized files have most likely been merged with hadd,
    // which adds densities instead of counts and weights every run alike
    // regardless of how many events it had. Re-normalizing here would hide
    // that, so the file is only reported as suspect.
    for (const auto& fam : kFamilies) {
      TH1* fx = file.Get<TH1>(fam.fx);
      if (!fx) continue;
      const Double_t area = fx->Integral("width");
      if (std::abs(area - 1.) > 1.e-3) {
        Warning("processMicrotrack",
                "'%s' is marked as normalized but its area is %.4g instead of "
                "1: were already normalized files merged with hadd? Merge the "
                "raw files instead and run this macro on the result",
                fam.fx, area);
      }
    }
  }
  else {
    Printf("\n  Normalized distributions, mean values by integration:");
    Printf("  ----------------------------------------------------\n");

    bool normalized = false;
    for (const auto& fam : kFamilies) {
      normalized |= normalizeFamily(file, fam);
    }
    Printf("");

    if (normalized) {
      TNamed marker(kNormMarker,
                    "f(x), x f(x) and x^2 f(x) divided by the bin width and "
                    "by the total weight of f(x)");
      marker.Write(kNormMarker, TObject::kOverwrite);
    }
  }

  // Map: histogram name -> (x axis, y axis)
  std::map<std::string, std::pair<const char*, const char*>> h1Axis = {
    {"fe", {"#varepsilon_{1} (keV)", "f(#varepsilon_{1}) (keV^{-1})"}},
    {"efe", {"#varepsilon_{1} (keV)", "#varepsilon_{1} f(#varepsilon_{1})"}},
    {"e2fe",
     {"#varepsilon_{1} (keV)",
      "#varepsilon^{2}_{1} f(#varepsilon_{1}) (keV)"}},
    {"fy", {"y (keV/#mum)", "f(y) ((keV/#mum)^{-1})"}},
    {"yfy", {"y (keV/#mum)", "y f(y)"}},
    {"y2fy", {"y (keV/#mum)", "y^{2} f(y) (keV/#mum)"}},
    {"fz", {"z_{1} (Gy)", "f(z_{1}) (Gy^{-1})"}},
    {"zfz", {"z_{1} (Gy)", "z_{1} f(z_{1})"}},
    {"z2fz", {"z_{1} (Gy)", "z^{2}_{1} f(z_{1}) (Gy)"}},
    {"Nsel", {"N_{sel}", "Counts"}},
    {"Nsite", {"N_{site}", "Counts"}},
    {"Nint", {"N_{int}", "Counts"}},
    {"KinE_in", {"T_{in} (MeV)", "Counts"}},
    {"KinE_out", {"T_{out} (MeV)", "Counts"}},
  };

  // Map: histogram name -> (x axis, y axis, z axis) for TH2
  std::map<std::string, std::tuple<const char*, const char*, const char*>>
    h2Axis = {
      {"Nsite_vs_e", {"#varepsilon_{1} (keV)", "N_{site}", "Counts"}},
    };

  // 2) Set axis titles on TH1 histograms
  for (const auto& kv : h1Axis) {
    TH1* h = file.Get<TH1>(kv.first.c_str());
    if (!h) {
      Warning("processMicrotrack", "Histogram '%s' not found", kv.first.c_str());
      continue;
    }
    h->GetXaxis()->SetTitle(kv.second.first);
    h->GetYaxis()->SetTitle(kv.second.second);
    h->Write("", TObject::kOverwrite);  // persist updates
  }

  // 3) Set axis titles on TH2 histograms
  for (const auto& kv : h2Axis) {
    TH2* h = file.Get<TH2>(kv.first.c_str());
    if (!h) {
      Warning("processMicrotrack", "Histogram '%s' not found", kv.first.c_str());
      continue;
    }
    h->GetXaxis()->SetTitle(std::get<0>(kv.second));
    h->GetYaxis()->SetTitle(std::get<1>(kv.second));
    h->GetZaxis()->SetTitle(std::get<2>(kv.second));
    h->Write("", TObject::kOverwrite);  // persist updates
  }

  // 4) Store one canvas per histogram, with the axis scales already set
  const Bool_t wasBatch = gROOT->IsBatch();
  gROOT->SetBatch(kTRUE);  // do not pop up windows in an interactive session

  TDirectory* plots = file.GetDirectory("plots");
  if (!plots) plots = file.mkdir("plots");

  for (const auto& plot : kPlots) {
    TH1* h = file.Get<TH1>(plot.hist);
    if (!h) continue;  // already reported by the axis title loops above

    // Once divided by the bin width, the entries and the mean reported by
    // ROOT no longer are the number of events and the frequency-mean value:
    // Scale() recomputes them from the weights. Showing that box would only
    // mislead, so it is switched off and the histogram rewritten.
    if (!plot.stats) {
      h->SetStats(kFALSE);
      h->Write("", TObject::kOverwrite);
    }

    zoomToContent(h);  // after the histogram is written, so the file keeps it whole

    const TString cname = TString("c_") + plot.hist;
    TCanvas canvas(cname, h->GetTitle(), 800, 600);
    canvas.SetLogx(plot.logx);
    canvas.SetLogy(plot.logy);
    canvas.SetGridx();
    canvas.SetGridy();
    h->Draw(plot.option);

    plots->cd();
    canvas.Write(cname, TObject::kOverwrite);
    file.cd();
  }

  gROOT->SetBatch(wasBatch);

  file.Close();
}
