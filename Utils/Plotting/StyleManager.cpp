#include "StyleManager.h"

namespace M3 {
namespace Plotting {
StyleManager::StyleManager(const std::string& styleConfigName) {
  _styleConfig = M3OpenConfig(styleConfigName);
}

std::string StyleManager::prettifyName(const std::string &origName, const std::string &nameType) const {
  YAML::Node prettyNames = _styleConfig["PrettyNames"][nameType];
  auto prettyName = GetFromManager<std::string>(prettyNames[origName], origName, __FILE__, __LINE__);

  return prettyName;
}

void StyleManager::setPalette(const int rootPlotStyle) const {
  // set the colour palette to one of the root palettes
  gStyle->SetPalette(rootPlotStyle);
}

void StyleManager::setPalette(const std::string& configStyleName) const {
  // set the colour palette to one of the palettes defined in PlottingConfig.yaml

  // get the definition of the provided style from the config file
  YAML::Node palettes = _styleConfig["ColorPallettes"];
  YAML::Node styleDef;
  if (palettes) {
    styleDef = palettes[configStyleName];
  }

  auto paletteDef = GetFromManager<std::vector<std::vector<double>>>(
    styleDef,
    std::vector<std::vector<double>>{
      {4.0},                         // NCont
      {0.0   , 0.33  , 0.66 , 1.0},  // stops
      {0.0   , 0.0   , 0.0  , 0.0},  // Reds
      {0.0   , 0.0   , 1.0  , 0.0},  // Greens
      {0.0   , 1.0   , 0.0  , 0.0}   // Blues
    }, __FILE__, __LINE__);
  const Int_t NCont = Int_t(paletteDef[0][0]);

  std::vector<double> stopVec = paletteDef[1];
  std::vector<double> redsVec = paletteDef[2];
  std::vector<double> greensVec = paletteDef[3];
  std::vector<double> bluesVec = paletteDef[4];

  // get the number of colour stops and check all vectors are same size
  const size_t NRGBs = stopVec.size();
  if (redsVec.size() != NRGBs || greensVec.size() != NRGBs ||
      bluesVec.size() != NRGBs)
  {
    MACH3LOG_ERROR("invalid colour palette defined in style config file: {}");
    MACH3LOG_ERROR("RGB arrays don't all have the same size, please fix that");
  }

  // now actually set the palette
  TColor::CreateGradientColorTable(int(NRGBs), stopVec.data(), redsVec.data(), greensVec.data(), bluesVec.data(), NCont);
  gStyle->SetNumberContours(NCont);
}

void StyleManager::setTH1Style(TH1 *hist, const std::string& styleName) const {
  // get the definition of the provided style from the config file
  YAML::Node TH1Styles = _styleConfig["TH1Styles"];
  YAML::Node styleDef ;
  if (TH1Styles) {
    styleDef = TH1Styles[styleName];
  }

  hist->SetMarkerColor(GetFromManager<Color_t>(styleDef["MarkerColor"], kRed, __FILE__, __LINE__));
  hist->SetMarkerStyle(GetFromManager<Color_t>(styleDef["MarkerStyle"], 7, __FILE__, __LINE__));
  hist->SetFillColor(GetFromManager<Color_t>(styleDef["FillColor"], kRed, __FILE__, __LINE__));
  hist->SetFillStyle(GetFromManager<Color_t>(styleDef["FillStyle"], 3003, __FILE__, __LINE__));
  hist->SetLineColor(GetFromManager<Color_t>(styleDef["LineColor"], kRed, __FILE__, __LINE__));
  hist->SetLineStyle(GetFromManager<Color_t>(styleDef["LineStyle"], 1, __FILE__, __LINE__));
}

void StyleManager::setTH1XRange(TH1 *hist) const {
  YAML::Node ranges = _styleConfig["HistogramRange"];
  if (!ranges) {
    return;
  }
  const auto name = hist->GetXaxis()->GetTitle();
  YAML::Node rangeNode = ranges[name];
  if (!rangeNode) {
    return;
  }

  auto range = Get<std::vector<double>>(rangeNode, __FILE__, __LINE__);
  if (range.size() != 2) {
    return;
  }
  TAxis *axis = hist->GetXaxis();
  const int nbins = axis->GetNbins();
  // Lower edge: snap to the nearest bin boundary, then use the bin starting there
  int first = axis->FindFixBin(range[0]);
  if (first < 1) {
    first = 1;
  } else if (first > nbins) {
    first = nbins;
  } else {
    const double lowEdge = axis->GetBinLowEdge(first);
    const double upEdge  = axis->GetBinUpEdge(first);
    // closer to the upper edge of this bin -> start at the next bin
    if (std::abs(range[0] - upEdge) < std::abs(range[0] - lowEdge)) {
      first = std::min(first + 1, nbins);
    }
  }

  // Upper edge: snap to the nearest bin boundary, then use the bin ending there
  int last = axis->FindFixBin(range[1]);
  if (last > nbins) {
    last = nbins;
  } else if (last < 1) {
    last = 1;
  } else {
    const double lowEdge = axis->GetBinLowEdge(last);
    const double upEdge  = axis->GetBinUpEdge(last);
    // closer to the lower edge of this bin -> end at the previous bin
    if (std::abs(range[1] - lowEdge) < std::abs(range[1] - upEdge)) {
      last = std::max(last - 1, 1);
    }
  }

  if (first > last) {
    MACH3LOG_WARN("Range [{}, {}] for {} collapses to an empty bin range, skipping", range[0], range[1], name);
    return;
  }

  MACH3LOG_TRACE("Setting range for kinem: {} requested [{}, {}], using [{}, {}] (bins {}-{})",
                 name, range[0], range[1], axis->GetBinLowEdge(first), axis->GetBinUpEdge(last), first, last);
  axis->SetRange(first, last);
}

double StyleManager::getBinWidthScale(const std::string &Name) const {
  constexpr const double DefaultScalingFactor = 10;
  if(!_styleConfig["BinWidthScaleFactor"]) return DefaultScalingFactor;

  return GetFromManager<double>(_styleConfig["BinWidthScaleFactor"][Name], DefaultScalingFactor, __FILE__, __LINE__);
}

} // namespace Plotting
} // namespace M3
