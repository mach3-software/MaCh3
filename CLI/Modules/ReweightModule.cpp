//MaCh3 includes
#include "Manager/Manager.h"
#include "Fitters/Processing/MCMCProcessor.h"
#include "CLI/Modules/ReweightModule.hpp"

namespace M3{
    
/// @brief Function to interpolate 2D graph for Normal Ordering
double ReweightModule::Graph_interpolateNO(TGraph2D* graph, double theta13, double dm32, double xmin, double xmax, double ymin, double ymax){
  if (!graph) {
    MACH3LOG_ERROR("Graph pointer is null");
    throw MaCh3Exception(__FILE__, __LINE__);
  }

  double chiSquared, prior;

  if (theta13 < xmax && theta13 > xmin && dm32 < ymax && dm32 > ymin) {
    chiSquared = graph->Interpolate(theta13, dm32);
    prior = std::exp(-0.5 * chiSquared);
  } else {
    prior = 0.0;
  }

  return prior;
}
    
/// @brief Function to interpolate 2D graph for Inverted Ordering
double ReweightModule::Graph_interpolateIO(TGraph2D* graph, double theta13, double dm32, double xmin, double xmax, double ymin, double ymax){
  if (!graph) {
    MACH3LOG_ERROR("Graph pointer is null");
    throw MaCh3Exception(__FILE__, __LINE__);
  }

  // The dm32 value is positive for in the TGraph2D so we should compare the abs value of the -delM32 values to get the chisq
  double mod_dm32 = std::abs(dm32);
  double chiSquared, prior;
  if (theta13 < xmax && theta13 > xmin && mod_dm32 < ymax && mod_dm32 > ymin) {
    chiSquared = graph->Interpolate(theta13, mod_dm32);
    prior = std::exp(-0.5 * chiSquared);
  } else {
    prior = 0.0;
  }

  return prior;
}
    
/// @brief Function to interpolate 1D graph
double ReweightModule::Graph_interpolate1D(TGraph* graph, double theta13, double xmin, double xmax){
  /// @todo double check implementation of TGraph interpolation for 1D
  if (!graph) {
    MACH3LOG_ERROR("Graph pointer is null");
    throw MaCh3Exception(__FILE__, __LINE__);
  }

  double chiSquared, prior;

  if (theta13 < xmax && theta13 > xmin) {
    chiSquared = graph->Eval(theta13);
    prior = std::exp(-0.5 * chiSquared);
  } else {
    prior = 0.0;
  }

  return prior;
}
    
/// @brief Get parameter information from MCMCProcessor
bool ReweightModule::GetParameterInfo(MCMCProcessor* processor, const std::string& paramName, double& mean, double& sigma, bool& isFlat){
  // Try to find the parameter index
  int paramIndex = processor->GetParamIndexFromName(paramName);

  if (paramIndex == M3::_BAD_INT_) { // This indicate parameter not found
    return false;
  }

  // Get parameter information
  TString title;
  processor->GetNthParameter(paramIndex, mean, sigma, title);
  isFlat = processor->GetParamFlat(paramIndex);

  return true;
}
    
/// @brief Load reweighting setting like 1D or 2D from YAML config
void ReweightModule::LoadReweightingSettings(std::vector<ReweightConfig>& reweightConfigs, const YAML::Node& reweight_settings) {
  // Experimental mode: set true only if you intentionally want multi-reweight support.
  constexpr bool kEnableExperimentalMultiReweight = false;
  if (kEnableExperimentalMultiReweight) {
    MACH3LOG_WARN("EXPERIMENTAL multi-reweight mode is enabled. This path is not validated and will break your other plotting scripts");
  }

  // iterate through the keys in the reweighting yaml creating and storing the ReweightConfig as we go
  for (const auto& reweight : reweight_settings) {
    const std::string& reweightKey = reweight.first.as<std::string>();
    const YAML::Node& reweightConfigNode = reweight.second;

    // Check if this particular reweight is enabled !!! Currently only support one reweight at a time so this defaults to enabled
    if (!GetFromManager<bool>(reweightConfigNode["Enabled"], true, __FILE__ , __LINE__)) {
      MACH3LOG_INFO("Skipping disabled reweight: {}", reweightKey);
      continue;
    }

    ReweightConfig reweightConfig;
    reweightConfig.key = reweightKey;
    reweightConfig.name = Get<std::string>(reweightConfigNode["ReweightName"], __FILE__ , __LINE__);
    auto ReweightType = Get<std::string>(reweightConfigNode["ReweightType"], __FILE__ , __LINE__);
    reweightConfig.dimension = Get<int>(reweightConfigNode["ReweightDim"], __FILE__ , __LINE__);
    reweightConfig.weightBranchName = kEnableExperimentalMultiReweight ? ("Weight_" + reweightKey) : "Weight";
    reweightConfig.enabled = true;

    auto paramNames = Get<std::vector<std::string>>(reweightConfigNode["ReweightVar"], __FILE__ , __LINE__);
    reweightConfig.paramNames = paramNames;
    reweightConfig.oldPriorValues.resize(paramNames.size());
    reweightConfig.flatPrior.resize(paramNames.size());

    // Handle different reweight types as they fill different members
    if (reweightConfig.dimension == 1) {
      if (ReweightType == "Gaussian") {
        reweightConfig.type = M3::kGaussian;
        // For Gaussian reweights, we need the parameter name(s) and prior values (mean, sigma pairs)
        // Get prior values - handle both single [mean, sigma] pair and list of pairs for safety
        auto priorNode = reweightConfigNode["ReweightPrior"];
        std::vector<std::vector<double>> allPriorValues;

        if (priorNode.IsSequence() && priorNode.size() > 0) {
          // Check if first element is a number (single [mean, sigma] pair) or sequence (list of pairs)
          if (priorNode[0].IsScalar()) {
              // Single [mean, sigma] pair - convert to list format
              auto newPriorValues = Get<std::vector<double>>(priorNode, __FILE__ , __LINE__);
              if (newPriorValues.size() == 2) {
                allPriorValues.push_back(newPriorValues);
              }
            }
            else {
              // List of [mean, sigma] pairs
              for (const auto& priorPair : priorNode) {
                auto newPriorValues = Get<std::vector<double>>(priorPair, __FILE__ , __LINE__);
                if (newPriorValues.size() == 2) {
                  allPriorValues.push_back(newPriorValues);
                }
              }
            }
          }

          reweightConfig.newPriorValues = allPriorValues;

          if (paramNames.empty() || allPriorValues.empty() || paramNames.size() != allPriorValues.size()) {
            MACH3LOG_ERROR("Invalid Gaussian reweight configuration for {}: {} parameters, {} prior pairs", reweightKey, paramNames.size(), allPriorValues.size());
            continue;
          }
        }
        else if (ReweightType == "TGraph" || ReweightType == "TGraph1D") {
          if(ReweightType == "TGraph") reweightConfig.type = M3::kTGraph;
          if(ReweightType == "TGraph1D") reweightConfig.type = M3::kTGraph1D;
          // For TGraph reweights, we need the parameter name and the TGraph file and name
          auto priorNode = reweightConfigNode["ReweightPrior"];
          std::string fileName = GetFromManager<std::string>(priorNode["file"], "", __FILE__ , __LINE__);
          std::string graphName = GetFromManager<std::string>(priorNode["graph_name"], "", __FILE__ , __LINE__);
          std::string graphNameNO = GetFromManager<std::string>(priorNode["graph_name_no"], "", __FILE__ , __LINE__);
          std::string graphNameIO = GetFromManager<std::string>(priorNode["graph_name_io"], "", __FILE__ , __LINE__);
          reweightConfig.fileName = fileName;
          reweightConfig.graphName = graphName;

          if (paramNames.empty() || paramNames.size() != 1 || fileName.empty()) {
            MACH3LOG_ERROR("Invalid TGraph reweight configuration for {}", reweightKey);
            continue;
          }

          // Load the 1D graph
          MACH3LOG_INFO("Loading 1D constraint from file: {}", reweightConfig.fileName);
          auto constraintFile = std::unique_ptr<TFile>(TFile::Open(reweightConfig.fileName.c_str(), "READ"));
          if (!constraintFile || constraintFile->IsZombie()) {
            MACH3LOG_ERROR("Failed to open constraint file: {}", reweightConfig.fileName);
            continue;
          }

          const bool useHierarchyGraphs = !graphNameNO.empty() && !graphNameIO.empty();
          if (useHierarchyGraphs) {
            std::unique_ptr<TGraph> graphNO(constraintFile->Get<TGraph>(graphNameNO.c_str()));
            std::unique_ptr<TGraph> graphIO(constraintFile->Get<TGraph>(graphNameIO.c_str()));

            if (!graphNO || !graphIO) {
              MACH3LOG_ERROR("Failed to load 1D NO/IO graphs: NO='{}', IO='{}'", graphNameNO, graphNameIO);
              continue;
            }

            auto clonedGraphNO = static_cast<TGraph*>(graphNO->Clone());
            clonedGraphNO->SetBit(kCanDelete, true);
            reweightConfig.graph_NO_1D = std::unique_ptr<TGraph>(clonedGraphNO);
            reweightConfig.graphNO_1D_xmin = 999999999;
            reweightConfig.graphNO_1D_xmax = -999999999;
            for (int i = 0; i < reweightConfig.graph_NO_1D->GetN(); ++i) {
              const double x = reweightConfig.graph_NO_1D->GetX()[i];
              if (x < reweightConfig.graphNO_1D_xmin) reweightConfig.graphNO_1D_xmin = x;
              if (x > reweightConfig.graphNO_1D_xmax) reweightConfig.graphNO_1D_xmax = x;
            }

            auto clonedGraphIO = static_cast<TGraph*>(graphIO->Clone());
            clonedGraphIO->SetBit(kCanDelete, true);
            reweightConfig.graph_IO_1D = std::unique_ptr<TGraph>(clonedGraphIO);
            reweightConfig.graphIO_1D_xmin = 999999999;
            reweightConfig.graphIO_1D_xmax = -999999999;
            for (int i = 0; i < reweightConfig.graph_IO_1D->GetN(); ++i) {
              const double x = reweightConfig.graph_IO_1D->GetX()[i];
              if (x < reweightConfig.graphIO_1D_xmin) reweightConfig.graphIO_1D_xmin = x;
              if (x > reweightConfig.graphIO_1D_xmax) reweightConfig.graphIO_1D_xmax = x;
            }

            MACH3LOG_INFO("Loaded 1D NO graph: {}", graphNameNO);
            MACH3LOG_INFO("Loaded 1D IO graph: {}", graphNameIO);
          } else {
          if (graphName.empty()) {
            MACH3LOG_ERROR("Invalid TGraph reweight configuration for {}: missing graph_name or graph_name_no/graph_name_io", reweightKey);
            continue;
          }

          std::unique_ptr<TGraph> graph(constraintFile->Get<TGraph>(reweightConfig.graphName.c_str()));
          if (graph) {
            auto clonedGraph = static_cast<TGraph*>(graph->Clone());
            clonedGraph->SetBit(kCanDelete, true);
            reweightConfig.graph_1D = std::unique_ptr<TGraph>(clonedGraph);
            reweightConfig.graph1D_xmin = 999999999;
            reweightConfig.graph1D_xmax = -999999999;
            for (int i = 0; i < reweightConfig.graph_1D->GetN(); ++i) {
              const double x = reweightConfig.graph_1D->GetX()[i];
              if (x < reweightConfig.graph1D_xmin) reweightConfig.graph1D_xmin = x;
              if (x > reweightConfig.graph1D_xmax) reweightConfig.graph1D_xmax = x;
            }
            MACH3LOG_INFO("Loaded 1D graph: {}", reweightConfig.graphName);
          } else {
            MACH3LOG_ERROR("Failed to load graph: {}", reweightConfig.graphName);
            continue;
          }
        }
      } else {
        MACH3LOG_ERROR("Unknown 1D reweight type: {} for {}", ReweightType, reweightKey);
      }
    }
    else if (reweightConfig.dimension == 2) {
      // 2D reweights need 2 parameter names
      if (paramNames.size() != 2) {
          MACH3LOG_ERROR("2D reweighting requires exactly 2 parameter names for {}", reweightKey);
          continue;
      }

      if (ReweightType == "TGraph2D") {
        reweightConfig.type = M3::kTGraph2D;
        auto priorConfig = reweightConfigNode["ReweightPrior"];
        reweightConfig.fileName = Get<std::string>(priorConfig["file"], __FILE__ , __LINE__);
        reweightConfig.graphName = Get<std::string>(priorConfig["graph_name"], __FILE__ , __LINE__);
        reweightConfig.hierarchyType = GetFromManager<std::string>(priorConfig["hierarchy"], "auto", __FILE__ , __LINE__);

        if (reweightConfig.fileName.empty() || reweightConfig.graphName.empty()) {
          MACH3LOG_ERROR("Invalid TGraph2D configuration for {}", reweightKey);
          continue;
        }

        // Load the 2D graphs
        MACH3LOG_INFO("Loading 2D constraint from file: {} (graph: {})", reweightConfig.fileName, reweightConfig.graphName);
        auto constraintFile = std::unique_ptr<TFile>(TFile::Open(reweightConfig.fileName.c_str(), "READ"));
        if (!constraintFile || constraintFile->IsZombie()) {
          MACH3LOG_ERROR("Failed to open constraint file: {}", reweightConfig.fileName);
          continue;
        }

        // Load both NO and IO graphs if hierarchy is auto
        if (reweightConfig.hierarchyType == "auto" || reweightConfig.hierarchyType == "NO") {
          std::string graphName_NO = reweightConfig.graphName + "_NO";
          MACH3LOG_INFO("Loading NO graph: {}", graphName_NO);

          std::unique_ptr<TGraph2D> graph_NO(constraintFile->Get<TGraph2D>(graphName_NO.c_str()));
          if (graph_NO) {
            // Create a completely independent copy
            auto cloned_graph = static_cast<TGraph2D*>(graph_NO->Clone());
            cloned_graph->SetDirectory(nullptr); // Detach from file
            cloned_graph->SetBit(kCanDelete, true); // Allow ROOT to delete it when we're done
            reweightConfig.graph_NO = std::unique_ptr<TGraph2D>(cloned_graph);
            reweightConfig.graphNO_xmin = reweightConfig.graph_NO->GetXmin();
            reweightConfig.graphNO_xmax = reweightConfig.graph_NO->GetXmax();
            reweightConfig.graphNO_ymin = reweightConfig.graph_NO->GetYmin();
            reweightConfig.graphNO_ymax = reweightConfig.graph_NO->GetYmax();
            MACH3LOG_INFO("Loaded NO graph: {}", graphName_NO);
          } else {
            MACH3LOG_ERROR("Failed to load NO graph: {}", graphName_NO);
          }
        }

        if (reweightConfig.hierarchyType == "auto" || reweightConfig.hierarchyType == "IO") {
          std::string graphName_IO = reweightConfig.graphName + "_IO";
          MACH3LOG_INFO("Loading IO graph: {}", graphName_IO);
          std::unique_ptr<TGraph2D> graph_IO(constraintFile->Get<TGraph2D>(graphName_IO.c_str()));
          if (graph_IO) {
            // Create a completely independent copy
            auto cloned_graph = static_cast<TGraph2D*>(graph_IO->Clone());
            cloned_graph->SetDirectory(nullptr); // Detach from file
            cloned_graph->SetBit(kCanDelete, true); // Allow ROOT to delete it when we're done
            reweightConfig.graph_IO = std::unique_ptr<TGraph2D>(cloned_graph);
            reweightConfig.graphIO_xmin = reweightConfig.graph_IO->GetXmin();
            reweightConfig.graphIO_xmax = reweightConfig.graph_IO->GetXmax();
            reweightConfig.graphIO_ymin = reweightConfig.graph_IO->GetYmin();
            reweightConfig.graphIO_ymax = reweightConfig.graph_IO->GetYmax();
            MACH3LOG_INFO("Loaded IO graph: {}", graphName_IO);
          }
          else {
            MACH3LOG_ERROR("Failed to load IO graph: {}", graphName_IO);
          }
        }

        constraintFile->Close();
      }
      else {
        MACH3LOG_ERROR("Unknown 2D reweight type: {} for {}", ReweightType, reweightKey);
        continue;
      }
    }
    else {
      MACH3LOG_ERROR("Unsupported reweight dimension: {} for {}", reweightConfig.dimension, reweightKey);
      continue;
    } // end check over dimensions

    reweightConfigs.push_back(std::move(reweightConfig));
    MACH3LOG_INFO("Added reweight configuration: {} ({}D, type: {})", reweightConfigs.back().name, reweightConfigs.back().dimension, ReweightType);
  } // end loop o er settings

  if (reweightConfigs.empty()) {
    MACH3LOG_ERROR("No valid reweight configurations found in config file");
    throw MaCh3Exception(__FILE__, __LINE__);
  } else if (!kEnableExperimentalMultiReweight && reweightConfigs.size() > 1) {
    MACH3LOG_ERROR("Currently only one reweight configuration is supported at a time, found {}", reweightConfigs.size());
    MACH3LOG_ERROR("To try multi-reweight anyway, set kEnableExperimentalMultiReweight=true in ReweightMCMC.cpp and recompile MaCh3.");
    throw MaCh3Exception(__FILE__, __LINE__);
  } else if (kEnableExperimentalMultiReweight && reweightConfigs.size() > 1) {
    MACH3LOG_WARN("Proceeding with {} reweights in EXPERIMENTAL mode.", reweightConfigs.size());
    MACH3LOG_WARN("Check your yaml to save as combined or separate weight branches");
  }
}
    
/// @brief Calculate 1D weight
double ReweightModule::Get1DWeight(const ReweightConfig& rwConfig, const std::map<std::string, double>& paramValues) {
  double weight = 1.;
  if(rwConfig.type == M3::kGaussian) {
    auto& paramNames = rwConfig.paramNames;
    //KS: Calculate reweight weight. Weights are multiplicative so we can do several reweights at once.
    /// @warning Big limitation is that code only works for uncorrelated parameters :(
    for (unsigned int j = 0; j < paramNames.size(); ++j)
    {
      auto name = rwConfig.paramNames.at(j);
      // Extract means and sigmas from the prior pairs
      auto newPriorPair = rwConfig.newPriorValues[j];
      double NewCentral = newPriorPair[0]; // mean
      double NewError  = newPriorPair[1];   // sigma

      double new_chi = (paramValues.at(name) - NewCentral)/NewError;
      double new_prior = std::exp(-0.5 * new_chi * new_chi);

      double old_chi = -1;
      double old_prior = -1;
      if(rwConfig.flatPrior[j]) {
        old_prior = 1.0;
      } else {
        auto oldPriorPair = rwConfig.oldPriorValues[j];
        double OldCentral = newPriorPair[0]; // mean
        double OldError  = newPriorPair[1];   // sigma

        old_chi = (paramValues.at(name) - OldCentral)/OldError;
        old_prior = std::exp(-0.5 * old_chi * old_chi);
      }
      weight *= new_prior/old_prior;
    }
  } else if (rwConfig.type == M3::kTGraph || rwConfig.type == M3::kTGraph1D) {
    double paramValue = paramValues.at(rwConfig.paramNames.at(0));
    if (rwConfig.graph_NO_1D && rwConfig.graph_IO_1D) {
      if (paramValue >= 0.0) {
        weight = Graph_interpolate1D(rwConfig.graph_NO_1D.get(), paramValue, rwConfig.graphNO_1D_xmin, rwConfig.graphNO_1D_xmax);
      } else {
        weight = Graph_interpolate1D(rwConfig.graph_IO_1D.get(), paramValue, rwConfig.graphIO_1D_xmin, rwConfig.graphIO_1D_xmax);
      }
    } else {
      weight = Graph_interpolate1D(rwConfig.graph_1D.get(), paramValue, rwConfig.graph1D_xmin, rwConfig.graph1D_xmax);
    }
  }
  return weight;
}
    
/// @brief Calculate 2D weight
double ReweightModule::Get2DWeight(const ReweightConfig& rwConfig, const std::map<std::string, double>& paramValues) {
  double weight = 1.;
  if (rwConfig.type == M3::kTGraph2D) {
    double dm32 = paramValues.at(rwConfig.paramNames.at(0));
    double theta13 = paramValues.at(rwConfig.paramNames.at(1));
    if (dm32 > 0) {
      // Normal Ordering
      if (rwConfig.graph_NO) {
        weight = Graph_interpolateNO(rwConfig.graph_NO.get(), theta13, dm32, rwConfig.graphNO_xmin, rwConfig.graphNO_xmax, rwConfig.graphNO_ymin, rwConfig.graphNO_ymax);
      } else {
        MACH3LOG_ERROR("NO graph not available for {}", rwConfig.key);
        weight = 0.0;
      }
    } else {
      // Inverted Ordering
      if (rwConfig.graph_IO) {
        weight = Graph_interpolateIO(rwConfig.graph_IO.get(), theta13, dm32, rwConfig.graphIO_xmin, rwConfig.graphIO_xmax, rwConfig.graphIO_ymin, rwConfig.graphIO_ymax);
      } else {
        MACH3LOG_ERROR("IO graph not available for {}", rwConfig.key);
        weight = 0.0;
      }
    }
  }
  return weight;
}
    
/// @brief Main executable responsible for reweighting MCMC chains
/// @param inputFile MCMC Chain file path
/// @param configFile Config file with reweighting settings
/// @author David Riley
/// @author Evan Goodman
/// @todo add a generic 2D reweight that is not dm32 and theta13 specific DWR
void ReweightModule::ReweightMCMC(const std::string& configFile, const std::string& inputFile){
  MACH3LOG_INFO("File for reweighting: {} with config {}", inputFile, configFile);
  // Load configuration
  const YAML::Node reweight_yaml = M3OpenConfig(configFile);
  const YAML::Node reweight_config = reweight_yaml["ReweightMCMC"];
  const YAML::Node weight_configs = reweight_config["WeightConfigs"];
  const bool legacy_config = !weight_configs.IsDefined();
  const YAML::Node reweight_settings = legacy_config ? reweight_config : weight_configs;
  const YAML::Node configured_settings = reweight_config["Settings"];
  const YAML::Node general_settings = configured_settings ? configured_settings : YAML::Node(YAML::NodeType::Map);
  if (!reweight_settings.IsMap() || !general_settings.IsMap()) {
    MACH3LOG_ERROR("ReweightMCMC configuration and settings must be maps");
    throw MaCh3Exception(__FILE__, __LINE__);
  }
  if (legacy_config) {
    MACH3LOG_INFO("Using legacy ReweightMCMC configuration layout");
  }

  const bool combineWeights = GetFromManager<bool>(general_settings["CombineReweights"], legacy_config, __FILE__ , __LINE__);
  if (combineWeights) {
    MACH3LOG_WARN("CombineWeights is enabled, final weight will be product of all individual weights. This is EXPERIMENTAL and may not be validated, use with caution.");
  } else {
    MACH3LOG_WARN("CombineWeights is disabled, all weights will appear in the output file and this may break your plotting/processing scripts!");
  }

  // Parse all reweight configurations first
  std::vector<ReweightConfig> reweightConfigs;
  LoadReweightingSettings(reweightConfigs, reweight_settings);

  // Create MCMCProcessor to get parameter information
  auto processor = std::make_unique<MCMCProcessor>(inputFile);
  processor->Initialise();

  // Validate that all required parameters exist in the chain
  /// @todo Get list only of unique parameters, this is repeating unnecessarily when adding more than 1 weight DWR
  for (auto& rwConfig : reweightConfigs) {
    for (size_t i = 0; i < rwConfig.paramNames.size(); ++i) {
      const auto& paramName = rwConfig.paramNames[i];
      int paramIndex = processor->GetParamIndexFromName(paramName);
      if (paramIndex == M3::_BAD_INT_) {
        MACH3LOG_ERROR("Parameter {} not found in MCMC chain", paramName);
        throw MaCh3Exception(__FILE__, __LINE__);
      }
      MACH3LOG_INFO("Parameter {} found in chain", paramName);

      double mean, sigma;
      bool isFlat;
      GetParameterInfo(processor.get(), paramName, mean, sigma, isFlat);

      rwConfig.oldPriorValues[i] = {mean, sigma};
      rwConfig.flatPrior[i] = isFlat;
    }
  }

  /// @todo Finish Asimov shifting implementation, for now just warn that Asimovs are not being properly handled
  // Get the settings for the MCMC
  auto TempFile = std::unique_ptr<TFile>(TFile::Open(inputFile.c_str(), "READ"));
  if (!TempFile || TempFile->IsZombie()) {
    MACH3LOG_ERROR("Cannot open MCMC file: {}", inputFile);
    throw MaCh3Exception(__FILE__ , __LINE__ );
  }
  std::unique_ptr<TMacro> Config(TempFile->Get<TMacro>("MaCh3_Config"));
  if (!Config) {
    MACH3LOG_ERROR("Didn't find MaCh3_Config tree in MCMC file! {}", inputFile.c_str());
    TempFile->ls();
    throw MaCh3Exception(__FILE__ , __LINE__ );
  }
  MACH3LOG_INFO("Loading YAML config from MCMC chain");
  YAML::Node Settings = TMacroToYAML(*Config);
  bool asimovfit = GetFromManager<bool>(Settings["General"]["Asimov"], false, __FILE__ , __LINE__);
  if (asimovfit) {
    MACH3LOG_WARN("MCMC chain was produced from an Asimov fit");
    MACH3LOG_WARN("ReweightMCMC does not currently handle Asimov shifting, results may be incorrect depending on what you want from me!");
  } else {
    MACH3LOG_INFO("Not an Asimov fit, proceeding with reweighting");
  }

  // Open input file and get tree
  auto inFile = std::unique_ptr<TFile>(TFile::Open(inputFile.c_str(), "READ"));
  if (!inFile || inFile->IsZombie()) {
    MACH3LOG_ERROR("Cannot open input file: {}", inputFile);
    throw MaCh3Exception(__FILE__, __LINE__);
  }

  std::unique_ptr<TTree> inTree(inFile->Get<TTree>("posteriors"));
  if (!inTree) {
    MACH3LOG_ERROR("Cannot find 'posteriors' tree in input file");
    throw MaCh3Exception(__FILE__, __LINE__);
  }

  // Create output file
  std::string configString = configFile.substr(configFile.find_last_of('/') + 1, configFile.find_last_of('.') - configFile.find_last_of('/') - 1);
  std::string outputFile = inputFile.substr(0, inputFile.find_last_of('.')) + "_reweighted_" + configString + ".root";
  auto outFile = std::unique_ptr<TFile>(TFile::Open(outputFile.c_str(), "RECREATE"));
  if (!outFile || outFile->IsZombie()) {
    MACH3LOG_ERROR("Cannot create output file: {}", outputFile);
    throw MaCh3Exception(__FILE__, __LINE__);
  }

  MACH3LOG_INFO("Output file will be: {}", outputFile);

  // Copy all the remaining objects into the out file (i.e. all but posteriors tree)
  TIter next(inFile->GetListOfKeys());
  while (TKey* key = dynamic_cast<TKey*>(next())) {
    inFile->cd();
    std::unique_ptr<TObject> obj(key->ReadObj());
    if (obj->IsA()->InheritsFrom(TDirectory::Class())) {
      // It's a folder, create and copy its contents
      TDirectory* srcDir = static_cast<TDirectory*>(obj.get());
      TDirectory* destDir = outFile->mkdir(srcDir->GetName());
      TIter nextSubKey(srcDir->GetListOfKeys());
      while (TKey* subKey = dynamic_cast<TKey*>(nextSubKey())) {
        srcDir->cd();
        std::unique_ptr<TObject> subObj(subKey->ReadObj());
        destDir->cd();
        subObj->Write();
      }
    } else if (std::string(key->GetName()) != "posteriors") {
      // Regular object, skip "posteriors" tree
      outFile->cd();
      obj->Write();
    }
  }

  // Clone the tree structure
  outFile->cd();
  std::unique_ptr<TTree> outTree(inTree->CloneTree(0));

  // Set up parameter reading
  std::map<std::string, double> paramValues;
  for (const auto& rwConfig : reweightConfigs) {
    for (const auto& paramName : rwConfig.paramNames) {
      if (paramValues.find(paramName) == paramValues.end()) {
        paramValues[paramName] = 0.0;
        // KS: Params other than Osc have branch like Param_, so we need to match it
        auto idx = processor->GetParamIndexFromName(paramName);
        auto BranchName = processor->GetBranchNames()[idx];
        inTree->SetBranchAddress(BranchName, &paramValues[paramName]);
        if (inTree->SetBranchAddress(BranchName, &paramValues[paramName]) < 0) {
          MACH3LOG_ERROR("Cannot read branch {} for parameter {}", BranchName, paramName);
          throw MaCh3Exception(__FILE__, __LINE__);
        }
      }
    }
  }

  // Add weight branches
  std::map<std::string, double> weights;
  std::map<std::string, TBranch*> weightBranches;

  if (combineWeights){
    weights["CombinedWeight"] = 1.0;
    weightBranches["CombinedWeight"] = outTree->Branch("Weight", &weights["CombinedWeight"], "Weight/D");
    MACH3LOG_INFO("Added combined weight branch: Weight");
  } else {
    for (const auto& rwConfig : reweightConfigs) {
      weights[rwConfig.weightBranchName] = 1.0;
      weightBranches[rwConfig.weightBranchName] = outTree->Branch(
        rwConfig.weightBranchName.c_str(), &weights[rwConfig.weightBranchName],
        (rwConfig.weightBranchName + "/D").c_str());
      MACH3LOG_INFO("Added weight branch: {}", rwConfig.weightBranchName);
    }
  }
  // For 2D reweight and non-gaussian (ie TGraph) 1D reweight we need to do it ourselves
  // Process all entries
  Long64_t nEntries = inTree->GetEntries();
  const Long64_t progressStep = (nEntries >= 20) ? (nEntries / 20) : 1;
  MACH3LOG_INFO("Processing {} entries", nEntries);

  /// @todo add tracking for how many events are outside the graph ranges for diagnostics DWR
  for (Long64_t i = 0; i < nEntries; ++i) {
    if (gVerboseLogging && nEntries > 100000 && (i % 100000 == 0)) {
      MACH3LOG_INFO("Reweight progress (posteriors): entry {}/{}", i, nEntries);
    }
    if (i % progressStep == 0) M3::Utils::PrintProgressBar(i, nEntries);

    inTree->GetEntry(i);

    // reset combined weight for this entry
    double combinedWeight = 1.0;
    // Calculate weights for all configurations
    for (const auto& rwConfig : reweightConfigs) {
      double weight = 1.0;
      if (rwConfig.dimension == 1) {
        weight = Get1DWeight(rwConfig, paramValues);
      } else if (rwConfig.dimension == 2) {
        weight = Get2DWeight(rwConfig, paramValues);
      }

      if (combineWeights) {
        combinedWeight *= weight;
      } else {
        weights[rwConfig.weightBranchName] = weight;
      }
    } // end loop over weights
    if (combineWeights) {
      weights["CombinedWeight"] = combinedWeight;
    }
    // Fill the output tree
    outTree->Fill();
  } // end loop over entries

  // Write and close
  outFile->cd();
  outTree->Write();

  // once we have finished the reweight save its configuration (reweightConfigNode) to the root file as a macro
  TMacro reweightMacro;
  reweightMacro.SetName("Reweight_Config");
  reweightMacro.SetTitle("ReweightMCMC configuration");
  std::stringstream ss;
  ss << reweight_settings;
  reweightMacro.AddLine(ss.str().c_str());
  reweightMacro.Write();

  MACH3LOG_INFO("Reweighting completed successfully!");
  MACH3LOG_INFO("Final reweighted file is: {}", outputFile);
}

ReweightModule::~ReweightModule() = default;

MaCh3ArgumentParser* ReweightModule::get_parser(){
  m_parser = std::make_unique<MaCh3ArgumentParser>("reweight", "1.0", argparse::default_arguments::help);
  m_parser->add_description("Tool for MCMC reweighting.");
  m_parser->add_argument("config")
  .help("Config file.")
  .metavar("CONFIG")
  .required();

  m_parser->add_argument("mcmc-output")
  .help("MCMC chain root file.")
  .metavar("MCMC_CHAIN")
  .required();

  m_parser->add_argument("-v", "--verbose")
  .help("Enable verbose progress logging (prints every 100000 entries).")
  .default_value(false)
  .implicit_value(true);

  return m_parser.get();
}
    
int ReweightModule::Run() {
  SetMaCh3LoggerFormat();

  std::string filename = m_parser->get<std::string>("mcmc-output");
  std::string config = m_parser->get<std::string>("config");

  if (m_parser->get<bool>("--verbose")) {
    gVerboseLogging = true;
    MACH3LOG_INFO("Verbose progress logging enabled (prints every 100000 entries)");
  }

  ReweightMCMC(config, filename);

  return 0;
}
} // namespace M3
