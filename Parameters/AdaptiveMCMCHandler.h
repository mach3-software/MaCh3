#pragma once

// MaCh3 Includes
#include "Manager/Manager.h"
#include "Parameters/ParameterHandlerUtils.h"

_MaCh3_Safe_Include_Start_ //{
#include "Math/DistFunc.h"
_MaCh3_Safe_Include_End_ //}


/// @brief Contains information about adaptive covariance matrix
/// @cite haario2001adaptive
/// @cite Garthwaite01092016
/// @author Henry Wallace
/// @author Hank Hua
/// @details Adaptation can be performed in two ways:
/// - **Haario/Roberts-Rosenthal style**: Uses a constant scale factor of
/// \f[
/// \frac{2.38}{\sqrt{N_\text{thrown}}}
/// \f]
///   where \f$N_\text{thrown}\f$ is the total number of non-fixed parameters
///   across ALL parameter handlers in the fit, since all handlers are proposed
///   simultaneously. This is set by MCMCBase via SetAdaptionScale().
/// - **Robbins-Monro style**: Dynamically updates the scale factor to target
///   a specific acceptance rate, potentially improving mixing. Starts from the same
///   scale, and also uses \f$N_\text{thrown}\f$ as the dimension of the search,
///   so every Robbins-Monro handler follows the same scale.
///
class AdaptiveMCMCHandler
{
 public:
  /// @brief Constructor
  AdaptiveMCMCHandler();

  /// @brief Destructor
  virtual ~AdaptiveMCMCHandler();

  /// @brief Print all class members
  void Print() const;

  /// @brief Read initial values from config file
  ///
  /// @param adapt_manager YAML node containing the configuration (`AdaptionOptions`).
  /// @param matrix_name_str Name of the covariance matrix block to configure.
  /// @param parameters Pointer to a vector of parameter values (nominal values).
  /// @param fixed Pointer to a vector of fixed parameter values.
  /// @return True if adaptive MCMC configuration was successfully initialized, false otherwise.
  bool InitFromConfig(const YAML::Node &adapt_manager, const std::string &matrix_name_str,
                      const std::vector<std::string> *parameter_names,
                      const std::vector<double> *parameters,
                      const std::vector<double> *fixed,
                      const std::vector<bool> *param_skip_adapt_flags,
                      const TMatrixDSym* throwMatrix,
                      const double initial_scale_);

  /// @brief If we don't have a covariance matrix to start from for adaptive tune we need to make one!
  void CreateNewAdaptiveCovariance();

  /// @brief HW: sets adaptive block matrix
  /// @param block_indices Values for sub-matrix blocks
  void SetAdaptiveBlocks(const std::vector<std::vector<int>> &block_indices);

  /// @brief HW: Save adaptive throw matrix to file
  void SaveAdaptiveToFile(const std::string &outFileName, const std::string &systematicName, const bool is_final = false);

  /// @brief sets throw matrix from a file
  /// @param matrix_file_name name of file matrix lives in
  /// @param matrix_name name of matrix in file
  /// @param means_name name of means vec in file
  void SetThrowMatrixFromFile(const std::string &matrix_file_name,
                              const std::string &matrix_name,
                              const std::string &means_name,
                              bool &use_adaptive);

  /// @brief Check if there are structures in matrix that could result in failure of adaption fits.
  /// this mostly cover cases of highly correlated block which seem to results in adaption failure
  /// @param covMatrix covariance matrix which we convert into correlation matrix
  void CheckMatrixValidityForAdaption(const TMatrixDSym *covMatrix) const;

  /// @brief Method to update adaptive MCMC
  /// @cite haario2001adaptive
  /// @param _fCurrVal Value of each parameter necessary for updating throw matrix
  void UpdateAdaptiveCovariance();

  /// @brief Tell whether we want reset step scale or not
  bool IndivStepScaleAdapt() const;

  /// @brief Tell whether matrix should be updated
  bool ShouldUpdateMatrixAdapt();

  /// @brief To be fair not a clue...
  bool AdaptionUpdate() const;

  /// @brief Tell if we are Skipping Adaption
  bool SkipAdaption() const;

  /// @brief Get the index of the parameter given its name
  /// @param name Name of the parameter
  /// @return Index of the parameter
  int GetParIndex(const std::string& name) const {
    // HH: Adapted from ParameterHandlerBase.cpp
    int index = M3::_BAD_INT_;
    for (size_t i = 0; i < _ParamNames->size(); i++) {
      if(name == _ParamNames->at(i)) {
        index = static_cast<int>(i);
        break;
      }
    }
    return index;
  }

  /// @brief Convert vector of parameter names to indices
  /// @param param_names Vector of parameter names
  /// @return Vector of parameter indices
  std::vector<int> GetParIndicesFromNames(const std::vector<std::string>& param_names) const {
    std::vector<int> indices;
    for (const auto& name : param_names) {
      int index = GetParIndex(name);
      if (index != M3::_BAD_INT_) {
        indices.push_back(index);
      } else {
        MACH3LOG_ERROR("Parameter name {} not found in parameter list", name);
        throw MaCh3Exception(__FILE__, __LINE__);
      }
    }
    return indices;
  }

  /// @brief Set the current values of the parameters
  void SetParams(const std::vector<double> *params)
  {
    _fCurrVal = params;
  }

  /// @brief Set the fixed parameters
  void SetFixed(const std::vector<double> *fix)
  {
    _fFixedPars = fix;
  }

  /// @brief Get the number of fixed parameters
  int GetNFixed() const
  {
    if (!_fFixedPars)
    {
      return 0;
    }
    int n_fixed = 0;
    for (int i = 0; i < static_cast<int>(_fFixedPars->size()); i++)
    {
      if ((*_fFixedPars)[i] < 0)
      {
        n_fixed++;
      }
    }
    return n_fixed;
  }

  /// @brief Get the current values of the parameters
  int GetNumParams() const
  {
    return static_cast<int>(_fCurrVal->size());
  }

  /// @brief Check if a parameter is fixed
  bool IsFixed(const int ipar) const
  {
    if (!_fFixedPars)
    {
      return false;
    }
    return ((*_fFixedPars)[ipar] < 0);
  }

  /// @brief Get number of updated params (skip non-adapt and fixed params)
  int GetNumberUpdatedParameters() const;
  /// @brief Get Current value of parameter
  double CurrVal(const int par_index) const;

  /// @brief Get Total Number of Steps
  int GetTotalSteps() const
  {
    return total_steps;
  }

  /// @brief Get step at which we start adding steps to the adaptive covariance
  int GetStartAdaptiveUpdate() const
  {
    return start_adaptive_update;
  }

  /// @brief Change Total Number of Steps to new value
  void SetTotalSteps(const int nsteps)
  {
    total_steps = nsteps;
  }

  /// @brief Increase by one number of total steps
  void IncrementNSteps()
  {
    total_steps++;
  }

  void IncrementAcceptedSteps()
  {
    prev_step_accepted = true;
  }

  /// @brief Return matrix used for adaption
  const TMatrixDSym *GetAdaptiveCovariance() const
  {
    return adaptive_covariance;
  }

  /// @brief Get the parameter means used in the adaptive handler
  std::vector<double> GetParameterMeans() const
  {
    return par_means;
  }

  /// @brief Get Name of Output File
  std::string GetOutFileName() const
  {
    return output_file_name;
  }

  /// @brief Get the current adaption scale
  double GetAdaptionScale() const
  {
    return adaption_scale;
  }

  /// @brief Set the adaption scale
  void SetAdaptionScale(const double scale)
  {
    adaption_scale = scale;
  }

  /// Use Robbins-Monro approach?
  bool GetStartRobbinsMonro() const
  {
    return use_robbins_monro && total_steps>start_adaptive_throw && total_steps<end_adaptive_update;
  }

  bool GetUseRobbinsMonro() const{
    return use_robbins_monro;
  }

  /// Update the scale factor for Robbins-Monro adaption
  void UpdateRobbinsMonroScale();

  /// @brief Set the dimension of the proposal used by Robbins-Monro, and calculate its constant step length
  /// @param n_dim Number of thrown parameters across all handlers proposed together
  void SetRobbinsMonroDimension(const int n_dim);

private:
  /// Meta variables related to adaption run time
  /// When do we start throwing
  int start_adaptive_throw;

  /// When do we stop update the adaptive matrix
  int start_adaptive_update;

  /// Steps between changing throw matrix
  int end_adaptive_update;

  /// Steps between changing throw matrix
  int adaptive_update_step;

  /// If you don't want to save every adaption then
  /// you can specify this here
  int adaptive_save_n_iterations;

  /// Name of the file to save the adaptive matrices into
  std::string output_file_name;

  /// Indices for block-matrix adaption
  std::vector<int> adapt_block_matrix_indices;

  /// Size of blocks for adaption
  std::vector<int> adapt_block_sizes;

  // Variables directedly linked to adaption
  /// Mean values for all parameters
  std::vector<double> par_means;

  /// Full adaptive covariance matrix
  TMatrixDSym *adaptive_covariance;

  /// Total number of MCMC steps
  int total_steps;

  /// Scaling factor
  double adaption_scale;

  /// Initial scaling factor
  double initial_scale;

  /// Vector of fixed parameters
  const std::vector<double> *_fFixedPars;

  /// Current values of parameters
  const std::vector<double> *_fCurrVal;

  /// Parameter names
  const std::vector<std::string> *_ParamNames;

  /// Acceptance rate in the current batch
  int acceptance_rate_batch_size;

  /// Target acceptance rate for Robbins Monro
  double target_acceptance;

  /// Use Robbins Monro https://arxiv.org/pdf/1006.3690
  bool use_robbins_monro;

  /// Constant "step scaling" factor for Robbins-Monro
  double c_robbins_monro;

  /// Dimension of the proposal used by Robbins-Monro
  int rm_n_dim = 0;

  /// Number of restarts for Robbins Monro (so far)
  int n_rm_restarts;

  /// Total number of restarts ALLOWED for Robbins Monro
  int total_rm_restarts;

  /// Need to keep track of whether previous step was accepted for RM
  bool prev_step_accepted;

  /// Parameters to skip during adaption
  const std::vector<bool>* _param_skip_adapt_flags;

  /// Initial throw matrix
  const TMatrixDSym* initial_throw_matrix;

  /// Flag to check if initial throw matrix has been saved
  bool initial_throw_matrix_saved = false;
};
