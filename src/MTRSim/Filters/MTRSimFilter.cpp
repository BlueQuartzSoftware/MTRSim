#include "MTRSimFilter.hpp"

#include "MTRSim/Filters/Algorithms/MTRSim.hpp"

#include "simplnx/Common/DataTypeUtilities.hpp"
#include "simplnx/DataStructure/DataArray.hpp"
#include "simplnx/DataStructure/DataPath.hpp"
#include "simplnx/Filter/Actions/CreateArrayAction.hpp"
#include "simplnx/Filter/Actions/CreateImageGeometryAction.hpp"
#include "simplnx/Parameters/BoolParameter.hpp"
#include "simplnx/Parameters/DataGroupCreationParameter.hpp"
#include "simplnx/Parameters/DataObjectNameParameter.hpp"
#include "simplnx/Parameters/DynamicTableParameter.hpp"
#include "simplnx/Parameters/FileSystemPathParameter.hpp"
#include "simplnx/Parameters/GeometrySelectionParameter.hpp"
#include "simplnx/Parameters/MultiArraySelectionParameter.hpp"
#include "simplnx/Parameters/NumberParameter.hpp"
#include "simplnx/Parameters/VectorParameter.hpp"
#include "simplnx/Parameters/util/DynamicTableInfo.hpp"

#include "LibMTRSim/ConfigIO.hpp"

#include <fmt/format.h>

#include <chrono>
#include <cmath>
#include <exception>
#include <filesystem>
#include <random>
#include <vector>

namespace fs = std::filesystem;

using namespace nx::core;

namespace nx::core
{
//------------------------------------------------------------------------------
std::string MTRSimFilter::name() const
{
  return FilterTraits<MTRSimFilter>::name.str();
}

//------------------------------------------------------------------------------
std::string MTRSimFilter::className() const
{
  return FilterTraits<MTRSimFilter>::className;
}

//------------------------------------------------------------------------------
Uuid MTRSimFilter::uuid() const
{
  return FilterTraits<MTRSimFilter>::uuid;
}

//------------------------------------------------------------------------------
std::string MTRSimFilter::humanName() const
{
  return "Generate Synthetic Microtexture";
}

//------------------------------------------------------------------------------
std::vector<std::string> MTRSimFilter::defaultTags() const
{
  return {className(), "MTRSim", "Synthetic", "Microtexture", "Generate"};
}

//------------------------------------------------------------------------------
Parameters MTRSimFilter::parameters() const
{
  Parameters params;

  params.insertSeparator(Parameters::Separator{"Configuration Source"});
  params.insertLinkableParameter(std::make_unique<BoolParameter>(k_UseConfigFile_Key, "Load Simulation Parameters from Config File",
                                                                 "When ON, read volume fractions, theta list, physical size/spacing, and seed from an MTRSim JSON config "
                                                                 "file instead of the fields below.",
                                                                 false));
  params.insert(std::make_unique<FileSystemPathParameter>(k_ConfigFilePath_Key, "MTRSim Config File (JSON)",
                                                          "MTRSim configuration JSON (same schema as the standalone tool). odfInputPath and nuggetVariance are ignored by "
                                                          "the filter.",
                                                          fs::path(""), FileSystemPathParameter::ExtensionsType{".json"}, FileSystemPathParameter::PathType::InputFile));

  params.insertSeparator(Parameters::Separator{"Simulation Parameters"});
  {
    DynamicTableInfo vfInfo;
    vfInfo.setRowsInfo(DynamicTableInfo::StaticVectorInfo(1));
    vfInfo.setColsInfo(DynamicTableInfo::DynamicVectorInfo(1, 3, "Comp {}"));
    params.insert(std::make_unique<DynamicTableParameter>(k_VolumeFractions_Key, "Volume Fraction",
                                                          "One value per ODF component; must match the component count and sum "
                                                          "to 1.0.",
                                                          vfInfo));
  }
  {
    DynamicTableInfo thetaInfo;
    thetaInfo.setRowsInfo(DynamicTableInfo::DynamicVectorInfo(1, 2, "Gaussian {}"));
    thetaInfo.setColsInfo(DynamicTableInfo::StaticVectorInfo(DynamicTableInfo::HeadersListType{"theta_x", "theta_y", "theta_z"}));
    params.insert(std::make_unique<DynamicTableParameter>(k_ThetaList_Key, "Theta List",
                                                          "Correlation lengths [theta_x, theta_y, theta_z] per latent Gaussian. "
                                                          "Needs >= (components - 1) rows. Same length unit as Physical "
                                                          "Size/Spacing.",
                                                          thetaInfo));
  }
  params.insert(std::make_unique<VectorFloat32ParameterType>(k_PhysicalSize_Key, "Physical Size (microns)",
                                                             "Domain extent X, Y, Z in microns. Set Z = 0 to generate a single-layer "
                                                             "(2D) microstructure.",
                                                             std::vector<float32>{38.1f, 12.7f, 0.0f}, std::vector<std::string>{"X", "Y", "Z"}));
  params.insert(std::make_unique<VectorFloat32ParameterType>(k_PhysicalSpacing_Key, "Physical Spacing (microns)", "Voxel spacing X,Y,Z.", std::vector<float32>{0.02f, 0.02f, 0.02f},
                                                             std::vector<std::string>{"X", "Y", "Z"}));

  params.insertSeparator(Parameters::Separator{"Input ODF"});
  params.insert(std::make_unique<GeometrySelectionParameter>(k_InputOdfGeometry_Key, "Input ODF Geometry", "Image Geometry holding the ODF (from the Read/Compute ODF filters).", DataPath{},
                                                             GeometrySelectionParameter::AllowedTypeSetType{IGeometry::Type::Image}));
  params.insert(std::make_unique<MultiArraySelectionParameter>(k_OdfComponentArrays_Key, "ODF Component Arrays",
                                                               "Ordered list of per-component ODF cell arrays. Order maps to Volume "
                                                               "Fraction columns.",
                                                               MultiArraySelectionParameter::ValueType{}, MultiArraySelectionParameter::AllowedArrayTypesType{IArray::ArrayType::DataArray},
                                                               GetAllNumericTypes(), MultiArraySelectionParameter::AllowedComponentShapesType{{1}}));

  params.insertSeparator(Parameters::Separator{"Random Number Seed Parameters"});
  params.insertLinkableParameter(std::make_unique<BoolParameter>(k_UseSeed_Key, "Use Seed for Random Generation", "When true the user can supply a fixed seed.", false));
  params.insert(std::make_unique<NumberParameter<uint64>>(k_SeedValue_Key, "Seed Value", "The seed fed into the random generator.", std::mt19937::default_seed));
  params.insert(std::make_unique<DataObjectNameParameter>(k_SeedArrayName_Key, "Stored Seed Value Array Name", "Top-level array recording the seed used.", "MTRSim SeedValue"));

  params.insertSeparator(Parameters::Separator{"Output Data Object(s)"});

  params.insert(std::make_unique<DataGroupCreationParameter>(k_OutputGeometry_Key, "Output Image Geometry", "Path of the new microstructure Image Geometry.", DataPath({"MTR Microstructure"})));
  params.insert(std::make_unique<DataObjectNameParameter>(k_CellAttrMatName_Key, "Cell Attribute Matrix Name", "Name of the created cell AttributeMatrix.", "Cell Data"));
  params.insert(std::make_unique<DataObjectNameParameter>(k_MtrIdsArrayName_Key, "MTR Ids Array Name", "Int32 per-voxel MTR component id (1-based).", "MTRIds"));
  params.insert(std::make_unique<DataObjectNameParameter>(k_EulersArrayName_Key, "Euler Angles Array Name", "Float32 3-component Bunge Euler angles [rad].", "Eulers"));

  params.insertLinkableParameter(std::make_unique<BoolParameter>(k_GeneratePolarColoring_Key, "Generate Polar Coloring",
                                                                 "Create a 3-component UInt8 RGB array using the MATLAB polar color "
                                                                 "mapping.",
                                                                 false));
  params.insert(std::make_unique<DataObjectNameParameter>(k_PolarColorsArrayName_Key, "Polar Colors Array Name", "UInt8 3-component RGB polar coloring.", "Polar Colors"));

  params.linkParameters(k_UseSeed_Key, k_SeedValue_Key, true);
  params.linkParameters(k_GeneratePolarColoring_Key, k_PolarColorsArrayName_Key, true);

  // Config-mode show/hide: when "Load from Config File" is ON, hide the manual simulation-parameter fields.
  //
  // Approach: DIRECT links (not nested). simplnx's Parameters::linkParameters() throws if the child key is
  // itself a linkable/group key (see Parameters.cpp: "Group '{}' cannot be a child of group '{}'"), so we
  // CANNOT make k_UseSeed_Key (a linkable controlling k_SeedValue_Key) a child of k_UseConfigFile_Key.
  // Instead we link the non-linkable seed children (k_SeedValue_Key, k_SeedArrayName_Key) directly to
  // useConfigFile==false. Note: a parameter active-state ORs across all of its groups, so k_SeedValue_Key
  // stays visible while k_UseSeed_Key is ON regardless of config mode; the "Use Seed" checkbox itself remains
  // visible in config mode but is inert because the config-file seed always wins (see executeImpl/preflightImpl).
  params.linkParameters(k_UseConfigFile_Key, k_ConfigFilePath_Key, true);
  params.linkParameters(k_UseConfigFile_Key, k_VolumeFractions_Key, false);
  params.linkParameters(k_UseConfigFile_Key, k_ThetaList_Key, false);
  params.linkParameters(k_UseConfigFile_Key, k_PhysicalSize_Key, false);
  params.linkParameters(k_UseConfigFile_Key, k_PhysicalSpacing_Key, false);
  params.linkParameters(k_UseConfigFile_Key, k_SeedValue_Key, false);
  params.linkParameters(k_UseConfigFile_Key, k_SeedArrayName_Key, false);

  return params;
}

//------------------------------------------------------------------------------
IFilter::VersionType MTRSimFilter::parametersVersion() const
{
  return 1;
}

//------------------------------------------------------------------------------
IFilter::UniquePointerType MTRSimFilter::clone() const
{
  return std::make_unique<MTRSimFilter>();
}

//------------------------------------------------------------------------------
IFilter::PreflightResult MTRSimFilter::preflightImpl(const DataStructure& /*dataStructure*/, const Arguments& filterArgs, const MessageHandler& /*messageHandler*/,
                                                     const std::atomic_bool& /*shouldCancel*/, const ExecutionContext& /*executionContext*/) const
{
  auto pOdfArrays = filterArgs.value<MultiArraySelectionParameter::ValueType>(k_OdfComponentArrays_Key);
  const bool useConfig = filterArgs.value<bool>(k_UseConfigFile_Key);
  auto pGenPolar = filterArgs.value<bool>(k_GeneratePolarColoring_Key);
  auto pOutGeomPath = filterArgs.value<DataPath>(k_OutputGeometry_Key);
  auto pCellAttrMatName = filterArgs.value<std::string>(k_CellAttrMatName_Key);
  auto pMtrIdsName = filterArgs.value<std::string>(k_MtrIdsArrayName_Key);
  auto pEulersName = filterArgs.value<std::string>(k_EulersArrayName_Key);
  auto pPolarName = filterArgs.value<std::string>(k_PolarColorsArrayName_Key);
  auto pSeedArrayName = filterArgs.value<std::string>(k_SeedArrayName_Key);

  nx::core::Result<OutputActions> resultOutputActions;
  std::vector<PreflightValue> preflightUpdatedValues;

  // Source the simulation parameters either from the MTRSim JSON config file or from the manual fields.
  std::vector<std::vector<double>> pVolumeFractions;
  std::vector<std::vector<double>> pThetaList;
  std::vector<float32> pSize;
  std::vector<float32> pSpacing;
  if(useConfig)
  {
    mtrsim::SimulationParams cfg;
    try
    {
      cfg = mtrsim::ParseConfigJson(filterArgs.value<FileSystemPathParameter::ValueType>(k_ConfigFilePath_Key));
    } catch(const std::exception& e)
    {
      return {.output_actions = MakeErrorResult<OutputActions>(-13520, fmt::format("MTRSim config file error: {}", e.what()))};
    }
    pVolumeFractions = {cfg.volume_fractions};
    pThetaList = cfg.theta_list;
    pSize = {static_cast<float32>(cfg.x_len), static_cast<float32>(cfg.y_len), static_cast<float32>(cfg.z_len)};
    pSpacing = {static_cast<float32>(cfg.dx), static_cast<float32>(cfg.dy), static_cast<float32>(cfg.dz)};
  }
  else
  {
    pVolumeFractions = filterArgs.value<DynamicTableParameter::ValueType>(k_VolumeFractions_Key);
    pThetaList = filterArgs.value<DynamicTableParameter::ValueType>(k_ThetaList_Key);
    pSize = filterArgs.value<std::vector<float32>>(k_PhysicalSize_Key);
    pSpacing = filterArgs.value<std::vector<float32>>(k_PhysicalSpacing_Key);
  }

  const usize numComponents = pOdfArrays.size();
  if(numComponents < 2)
  {
    return {.output_actions = MakeErrorResult<OutputActions>(-13501, "MTRSim requires at least 2 ODF component arrays.")};
  }
  if(pVolumeFractions.size() != 1 || pVolumeFractions[0].size() != numComponents)
  {
    return {.output_actions = MakeErrorResult<OutputActions>(-13502, fmt::format("Volume Fraction must be 1 row x {} columns (one "
                                                                                 "per ODF component).",
                                                                                 numComponents))};
  }
  for(double v : pVolumeFractions[0])
  {
    if(v < 0.0 || v > 1.0)
    {
      return {.output_actions = MakeErrorResult<OutputActions>(-13507, fmt::format("Each Volume Fraction value must be in the range "
                                                                                   "[0, 1] (got {:.4f}).",
                                                                                   v))};
    }
  }
  double vfSum = 0.0;
  for(double v : pVolumeFractions[0])
  {
    vfSum += v;
  }
  if(std::abs(vfSum - 1.0) > 1.0e-3)
  {
    return {.output_actions = MakeErrorResult<OutputActions>(-13503, fmt::format("Volume Fraction values must sum to 1.0 (got {:.4f}).", vfSum))};
  }
  if(pThetaList.size() < numComponents - 1)
  {
    return {.output_actions = MakeErrorResult<OutputActions>(-13504, fmt::format("Theta List needs at least {} rows (components - 1).", numComponents - 1))};
  }
  for(const auto& row : pThetaList)
  {
    if(row.size() != 3)
    {
      return {.output_actions = MakeErrorResult<OutputActions>(-13505, "Each Theta List row must have exactly 3 columns.")};
    }
  }

  if(pSpacing[0] <= 0.0f || pSpacing[1] <= 0.0f)
  {
    return {.output_actions = MakeErrorResult<OutputActions>(-13506, "Physical Spacing X and Y must be greater than 0.")};
  }

  const auto dim = [](float len, float sp) { return static_cast<usize>(std::max(std::lround(len / sp), 1L)); };
  const usize nx = dim(pSize[0], pSpacing[0]);
  const usize ny = dim(pSize[1], pSpacing[1]);
  const usize nz = (pSize[2] <= 0.0f) ? 1 : dim(pSize[2], pSpacing[2]);

  const std::vector<usize> imageGeomDimsXYZ = {nx, ny, nz};
  const std::vector<float32> origin = {0.0f, 0.0f, 0.0f};
  const std::vector<float32> spacingXYZ = {pSpacing[0], pSpacing[1], pSpacing[2]};
  auto tupleShapeZYX = TupleShapeType::Create({nz, ny, nx}, pOutGeomPath.toString());
  if(tupleShapeZYX.invalid())
  {
    return {.output_actions = ConvertInvalidResult<OutputActions>(std::move(tupleShapeZYX))};
  }

  const auto lengthUnit = useConfig ? IGeometry::LengthUnit::Millimeter : IGeometry::LengthUnit::Micrometer;
  resultOutputActions.value().appendAction(std::make_unique<CreateImageGeometryAction>(pOutGeomPath, imageGeomDimsXYZ, origin, spacingXYZ, pCellAttrMatName, lengthUnit));

  const DataPath cellAttrMatPath = pOutGeomPath.createChildPath(pCellAttrMatName);
  resultOutputActions.value().appendAction(std::make_unique<CreateArrayAction>(DataType::int32, tupleShapeZYX.value(), std::vector<usize>{1}, cellAttrMatPath.createChildPath(pMtrIdsName)));
  resultOutputActions.value().appendAction(std::make_unique<CreateArrayAction>(DataType::float32, tupleShapeZYX.value(), std::vector<usize>{3}, cellAttrMatPath.createChildPath(pEulersName)));
  if(pGenPolar)
  {
    resultOutputActions.value().appendAction(std::make_unique<CreateArrayAction>(DataType::uint8, tupleShapeZYX.value(), std::vector<usize>{3}, cellAttrMatPath.createChildPath(pPolarName)));
  }
  resultOutputActions.value().appendAction(std::make_unique<CreateArrayAction>(DataType::uint64, TupleShapeType({1}), std::vector<usize>{1}, DataPath({pSeedArrayName})));

  if(useConfig)
  {
    preflightUpdatedValues.push_back({"Parameter Source", "Config file: " + filterArgs.value<FileSystemPathParameter::ValueType>(k_ConfigFilePath_Key).string()});
  }
  preflightUpdatedValues.push_back({"Output Grid (X, Y, Z)", fmt::format("{} x {} x {}", nx, ny, nz)});
  preflightUpdatedValues.push_back({"Number of ODF Components", std::to_string(numComponents)});

  return {.output_actions = std::move(resultOutputActions), .output_values = std::move(preflightUpdatedValues)};
}

//------------------------------------------------------------------------------
Result<> MTRSimFilter::executeImpl(DataStructure& dataStructure, const Arguments& filterArgs, const PipelineFilter* /*pipelineNode*/, const MessageHandler& messageHandler,
                                   const std::atomic_bool& shouldCancel, const ExecutionContext& /*executionContext*/) const
{
  MTRSimInputValues inputValues;
  inputValues.input_odf_geometry_path = filterArgs.value<DataPath>(k_InputOdfGeometry_Key);
  inputValues.odf_component_paths = filterArgs.value<MultiArraySelectionParameter::ValueType>(k_OdfComponentArrays_Key);
  inputValues.generate_polar_coloring = filterArgs.value<bool>(k_GeneratePolarColoring_Key);
  inputValues.output_geometry_path = filterArgs.value<DataPath>(k_OutputGeometry_Key);
  inputValues.cell_attr_mat_name = filterArgs.value<std::string>(k_CellAttrMatName_Key);
  inputValues.mtr_ids_array_name = filterArgs.value<std::string>(k_MtrIdsArrayName_Key);
  inputValues.eulers_array_name = filterArgs.value<std::string>(k_EulersArrayName_Key);
  inputValues.polar_colors_array_name = filterArgs.value<std::string>(k_PolarColorsArrayName_Key);

  // Resolve ALL simulation parameters (volume fractions, theta, size, spacing, seed)
  // from whichever source the user has selected — config file or manual fields.
  // The config file is parsed at most ONCE here; the algorithm is config-agnostic.
  const bool useConfig = filterArgs.value<bool>(k_UseConfigFile_Key);
  uint64 seed = 0;
  if(useConfig)
  {
    mtrsim::SimulationParams cfg;
    try
    {
      cfg = mtrsim::ParseConfigJson(filterArgs.value<FileSystemPathParameter::ValueType>(k_ConfigFilePath_Key));
    } catch(const std::exception& e)
    {
      return MakeErrorResult(-13521, fmt::format("MTRSim config file error: {}", e.what()));
    }
    inputValues.volume_fractions = {cfg.volume_fractions};
    inputValues.theta_list = cfg.theta_list;
    inputValues.physical_size = {static_cast<float32>(cfg.x_len), static_cast<float32>(cfg.y_len), static_cast<float32>(cfg.z_len)};
    inputValues.physical_spacing = {static_cast<float32>(cfg.dx), static_cast<float32>(cfg.dy), static_cast<float32>(cfg.dz)};
    seed = cfg.seed;
    if(seed == 0) // seed:0 (or absent) means "generate one"
    {
      seed = static_cast<uint64>(std::chrono::steady_clock::now().time_since_epoch().count());
    }
  }
  else
  {
    inputValues.volume_fractions = filterArgs.value<DynamicTableParameter::ValueType>(k_VolumeFractions_Key);
    inputValues.theta_list = filterArgs.value<DynamicTableParameter::ValueType>(k_ThetaList_Key);
    inputValues.physical_size = filterArgs.value<std::vector<float32>>(k_PhysicalSize_Key);
    inputValues.physical_spacing = filterArgs.value<std::vector<float32>>(k_PhysicalSpacing_Key);
    seed = filterArgs.value<uint64>(k_SeedValue_Key);
    if(!filterArgs.value<bool>(k_UseSeed_Key))
    {
      seed = static_cast<uint64>(std::chrono::steady_clock::now().time_since_epoch().count());
    }
  }
  dataStructure.getDataRefAs<UInt64ArrayType>(DataPath({filterArgs.value<std::string>(k_SeedArrayName_Key)}))[0] = seed;
  inputValues.seed = seed;

  return MTRSim(dataStructure, messageHandler, shouldCancel, &inputValues)();
}

//------------------------------------------------------------------------------
Result<Arguments> MTRSimFilter::FromSIMPLJson(const nlohmann::json& /*json*/)
{
  Arguments args = MTRSimFilter().getDefaultArguments();

  std::vector<Result<>> results;

  /* This is a NEW filter and has no SIMPL (DREAM3D v6) equivalent. */

  Result<> conversionResult = MergeResults(std::move(results));

  return ConvertResultTo<Arguments>(std::move(conversionResult), std::move(args));
}

} // namespace nx::core
