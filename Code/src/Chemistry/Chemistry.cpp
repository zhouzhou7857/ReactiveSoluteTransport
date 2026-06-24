/*
 * Chemistry.cpp
 *
 *  Created on: 2025/12/11
 *      Author: delphine and Wenyu
 */

#include "Chemistry.h"
#include "../Utilitaries/Constantes.h"
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <cmath>
#include <map>
#include <sstream>

using namespace std;

double INITIAL_REACTIVE_CONCENTRATION = DEFAULT_INITIAL_REACTIVE_CONCENTRATION;
double REACTIVE_CONCENTRATION_DECAY = DEFAULT_REACTIVE_CONCENTRATION_DECAY;
double REACTIVE_TO_MINERAL_STOICH = DEFAULT_REACTIVE_TO_MINERAL_STOICH;
double MINERAL_MOLAR_VOLUME = DEFAULT_MINERAL_MOLAR_VOLUME;
double FRACTURE_OUT_OF_PLANE_THICKNESS = DEFAULT_FRACTURE_OUT_OF_PLANE_THICKNESS;
double DELTA_V_FAST1_AMPLITUDE = DEFAULT_DELTA_V_FAST1_AMPLITUDE;
double DELTA_V_FAST1_RATE = DEFAULT_DELTA_V_FAST1_RATE;
double DELTA_V_FAST2_AMPLITUDE = DEFAULT_DELTA_V_FAST2_AMPLITUDE;
double DELTA_V_FAST2_RATE = DEFAULT_DELTA_V_FAST2_RATE;
double DELTA_V_SLOW_LINEAR_RATE = DEFAULT_DELTA_V_SLOW_LINEAR_RATE;
double DELTA_V_REFERENCE_WATER_VOLUME = DEFAULT_DELTA_V_REFERENCE_WATER_VOLUME;
double RATIONAL_PRECIP_PINF = 0.0;
double RATIONAL_PRECIP_WEIGHT = 0.0;
double RATIONAL_PRECIP_A10_RATE = 0.0;
double RATIONAL_PRECIP_A2_RATE = 0.0;
double EFFECTIVE_DIFFUSION_COEFFICIENT = 0.0;
double EFFECTIVE_DIFFUSION_TIME = 0.0;
double MINIMUM_FRACTURE_APERTURE = DEFAULT_MINIMUM_FRACTURE_APERTURE;
bool USE_RATIONAL_PRECIPITATION_LAW = false;
bool USE_VP_WIDTH_CORRECTION = false;
bool USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR = false;
bool CHEMISTRY_DEBUG_LOGGING = false;
bool USE_COSCALING_RESPONSE_SURFACE = false;
bool USE_GYPSUM_CALCITE_TIME_FUNCTIONS = false;
double INITIAL_CA_CONC_MOL_PER_M3 = DEFAULT_INITIAL_CA_CONC_MOL_PER_M3;
double INITIAL_ALK_CONC_MOL_PER_M3 = DEFAULT_INITIAL_ALK_CONC_MOL_PER_M3;
double INITIAL_SO4_CONC_MOL_PER_M3 = DEFAULT_INITIAL_SO4_CONC_MOL_PER_M3;
double CALCITE_MOLAR_VOLUME = DEFAULT_CALCITE_MOLAR_VOLUME;
double GYPSUM_MOLAR_VOLUME = DEFAULT_GYPSUM_MOLAR_VOLUME;
double FIXED_CALCITE_PINF = 0.0;
double FIXED_CALCITE_WEIGHT = 0.0;
double FIXED_CALCITE_A10_RATE = 0.0;
double FIXED_CALCITE_A2_RATE = 0.0;
double FIXED_GYPSUM_PINF = 0.0;
double FIXED_GYPSUM_WEIGHT = 0.0;
double FIXED_GYPSUM_A10_RATE = 0.0;
double FIXED_GYPSUM_A2_RATE = 0.0;
double FIXED_CALCITE_FAST1_AMPLITUDE = 0.0;
double FIXED_CALCITE_FAST1_RATE = 0.0;
double FIXED_CALCITE_FAST2_AMPLITUDE = 0.0;
double FIXED_CALCITE_FAST2_RATE = 0.0;
double FIXED_CALCITE_LINEAR_RATE = 0.0;
double FIXED_GYPSUM_FAST1_AMPLITUDE = 0.0;
double FIXED_GYPSUM_FAST1_RATE = 0.0;
double FIXED_GYPSUM_FAST2_AMPLITUDE = 0.0;
double FIXED_GYPSUM_FAST2_RATE = 0.0;
double FIXED_GYPSUM_LINEAR_RATE = 0.0;

static const double R_EPS = 1.0E-30;
static std::vector<CoScalingSurfaceRow> COSCALING_RESPONSE_SURFACE;
static bool COSCALING_WARNED_R_LOW = false;
static bool COSCALING_WARNED_R_HIGH = false;

// Current chemistry core:
// the active path uses particle age and a fixed PHREEQC-derived cumulative
// mineral-volume law F_ref(t). Particle representative volume is only a
// weight relative to the PHREEQC reference water volume Vref.

// added by DR on 2025/12/11 - function that returns the change in aperture for a given time spent in the fracture mesh
/*double ChemicalFunction(double fract_time,int nb_part){
  double delta_b=0;
  return delta_b;
}*/
// added by Wenyu on 2025/12/30 - function that updates aperture over one reaction time step
#include <algorithm> // std::max
// Avoid negative aperture
//namespace chemistry {

/*static inline double safe_ratio(int Nb, int Nt)
{
    if (Nt <= 0) return 0.0;
    if (Nb <= 0) return 0.0;
    return static_cast<double>(Nb) / static_cast<double>(Nt);
}*/
// Legacy helper for the old empirical particle-count coupling.
// Not used by the current PHREEQC-derived F_ref(t) coupling path.
double safe_ratio(double Nb, double Nt)
{
    if (Nt <= 0) return 0.0;
    if (Nb <= 0) return 0.0;
    return std::min(1.0, (double)Nb / (double)Nt);
}
// Legacy empirical aperture update using the effective segment throughput Nb
// normalized by a reference injected particle count Nt.
// Not used by the current PHREEQC-derived F_ref(t) coupling path.
double ComputeAperture(double b_old, double t, double Nb, double Nt, bool clamp_nonnegative)
{
    if (t < 0.0) t = 0.0;
    if (Nt <= 0) return b_old;
    if (Nb < 0) Nb = 0;

    const double ratio = safe_ratio(Nb, Nt);
    const double delta = K_REACTION * t * ratio;     // k * t * (Nb/Nt)
    double b_new = b_old - delta;

    if (clamp_nonnegative) b_new = std::max(0.0, b_new);
    if (b_new < 1e-8) b_new = 0.0;
    return b_new;
}
// Legacy aperture-delta helper.
// Not used by the current PHREEQC-derived F_ref(t) coupling path.
double ComputeDeltaAperture(double b, double t, double Nb, double Nt, bool clamp_nonnegative)
{
    const double b_new = ComputeAperture(b, t, Nb, Nt, clamp_nonnegative);
    return b_new - b;
}

void ResetChemistryParametersToDefaults()
{
	INITIAL_REACTIVE_CONCENTRATION = DEFAULT_INITIAL_REACTIVE_CONCENTRATION;
	REACTIVE_CONCENTRATION_DECAY = DEFAULT_REACTIVE_CONCENTRATION_DECAY;
	REACTIVE_TO_MINERAL_STOICH = DEFAULT_REACTIVE_TO_MINERAL_STOICH;
	MINERAL_MOLAR_VOLUME = DEFAULT_MINERAL_MOLAR_VOLUME;
	FRACTURE_OUT_OF_PLANE_THICKNESS = DEFAULT_FRACTURE_OUT_OF_PLANE_THICKNESS;
	DELTA_V_FAST1_AMPLITUDE = DEFAULT_DELTA_V_FAST1_AMPLITUDE;
	DELTA_V_FAST1_RATE = DEFAULT_DELTA_V_FAST1_RATE;
	DELTA_V_FAST2_AMPLITUDE = DEFAULT_DELTA_V_FAST2_AMPLITUDE;
	DELTA_V_FAST2_RATE = DEFAULT_DELTA_V_FAST2_RATE;
	DELTA_V_SLOW_LINEAR_RATE = DEFAULT_DELTA_V_SLOW_LINEAR_RATE;
	DELTA_V_REFERENCE_WATER_VOLUME = DEFAULT_DELTA_V_REFERENCE_WATER_VOLUME;
	RATIONAL_PRECIP_PINF = 0.0;
	RATIONAL_PRECIP_WEIGHT = 0.0;
	RATIONAL_PRECIP_A10_RATE = 0.0;
	RATIONAL_PRECIP_A2_RATE = 0.0;
	EFFECTIVE_DIFFUSION_COEFFICIENT = 0.0;
	EFFECTIVE_DIFFUSION_TIME = 0.0;
	MINIMUM_FRACTURE_APERTURE = DEFAULT_MINIMUM_FRACTURE_APERTURE;
	USE_RATIONAL_PRECIPITATION_LAW = false;
	USE_VP_WIDTH_CORRECTION = false;
	USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR = false;
	CHEMISTRY_DEBUG_LOGGING = false;
	USE_COSCALING_RESPONSE_SURFACE = false;
	USE_GYPSUM_CALCITE_TIME_FUNCTIONS = false;
	INITIAL_CA_CONC_MOL_PER_M3 = DEFAULT_INITIAL_CA_CONC_MOL_PER_M3;
	INITIAL_ALK_CONC_MOL_PER_M3 = DEFAULT_INITIAL_ALK_CONC_MOL_PER_M3;
	INITIAL_SO4_CONC_MOL_PER_M3 = DEFAULT_INITIAL_SO4_CONC_MOL_PER_M3;
	CALCITE_MOLAR_VOLUME = DEFAULT_CALCITE_MOLAR_VOLUME;
	GYPSUM_MOLAR_VOLUME = DEFAULT_GYPSUM_MOLAR_VOLUME;
	FIXED_CALCITE_PINF = 0.0;
	FIXED_CALCITE_WEIGHT = 0.0;
	FIXED_CALCITE_A10_RATE = 0.0;
	FIXED_CALCITE_A2_RATE = 0.0;
	FIXED_GYPSUM_PINF = 0.0;
	FIXED_GYPSUM_WEIGHT = 0.0;
	FIXED_GYPSUM_A10_RATE = 0.0;
	FIXED_GYPSUM_A2_RATE = 0.0;
	FIXED_CALCITE_FAST1_AMPLITUDE = 0.0;
	FIXED_CALCITE_FAST1_RATE = 0.0;
	FIXED_CALCITE_FAST2_AMPLITUDE = 0.0;
	FIXED_CALCITE_FAST2_RATE = 0.0;
	FIXED_CALCITE_LINEAR_RATE = 0.0;
	FIXED_GYPSUM_FAST1_AMPLITUDE = 0.0;
	FIXED_GYPSUM_FAST1_RATE = 0.0;
	FIXED_GYPSUM_FAST2_AMPLITUDE = 0.0;
	FIXED_GYPSUM_FAST2_RATE = 0.0;
	FIXED_GYPSUM_LINEAR_RATE = 0.0;
	COSCALING_RESPONSE_SURFACE.clear();
	COSCALING_WARNED_R_LOW = false;
	COSCALING_WARNED_R_HIGH = false;
}

void ConfigureChemistryParameters(double initial_concentration,double concentration_decay,
		double stoich,double molar_volume,double fracture_thickness,
		double minimum_fracture_aperture,bool chemistry_debug_logging)
{
	INITIAL_REACTIVE_CONCENTRATION = initial_concentration;
	REACTIVE_CONCENTRATION_DECAY = concentration_decay;
	REACTIVE_TO_MINERAL_STOICH = stoich;
	MINERAL_MOLAR_VOLUME = molar_volume;
	FRACTURE_OUT_OF_PLANE_THICKNESS = fracture_thickness;
	MINIMUM_FRACTURE_APERTURE = minimum_fracture_aperture;
	CHEMISTRY_DEBUG_LOGGING = chemistry_debug_logging;
}

void ConfigureMineralVolumeLaw(double fast1_amplitude,double fast1_rate,
		double fast2_amplitude,double fast2_rate,double slow_linear_rate)
{
	DELTA_V_FAST1_AMPLITUDE = fast1_amplitude;
	DELTA_V_FAST1_RATE = fast1_rate;
	DELTA_V_FAST2_AMPLITUDE = fast2_amplitude;
	DELTA_V_FAST2_RATE = fast2_rate;
	DELTA_V_SLOW_LINEAR_RATE = slow_linear_rate;
	USE_RATIONAL_PRECIPITATION_LAW = false;
}

void ConfigureRationalPrecipitationLaw(double pinf,double weight,
		double a10_rate,double a2_rate)
{
	RATIONAL_PRECIP_PINF = pinf;
	RATIONAL_PRECIP_WEIGHT = std::max(0.0,std::min(1.0,weight));
	RATIONAL_PRECIP_A10_RATE = std::max(0.0,a10_rate);
	RATIONAL_PRECIP_A2_RATE = std::max(0.0,a2_rate);
	USE_RATIONAL_PRECIPITATION_LAW = true;
}

// Set the PHREEQC reference water volume Vref used in:
// scale = V_particle / Vref.
// In the current benchmark Vref is the total injected supersaturated water
// volume, not a per-particle water volume.
void ConfigureMineralVolumeScaling(double reference_water_volume)
{
	if (reference_water_volume>0.0){
		DELTA_V_REFERENCE_WATER_VOLUME = reference_water_volume;
	}
}

void ConfigureFractureOutOfPlaneThickness(double fracture_thickness)
{
	if (fracture_thickness>0.0){
		FRACTURE_OUT_OF_PLANE_THICKNESS = fracture_thickness;
	}
}

void ConfigureVpWidthCorrection(bool enable_width_correction)
{
	USE_VP_WIDTH_CORRECTION = enable_width_correction;
}

void ConfigureEffectiveDiffusionHeightFactor(bool enable_factor,double diffusion_coefficient,double diffusion_time)
{
	USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR = enable_factor;
	if (diffusion_coefficient>=0.0){
		EFFECTIVE_DIFFUSION_COEFFICIENT = diffusion_coefficient;
	}
	if (diffusion_time>=0.0){
		EFFECTIVE_DIFFUSION_TIME = diffusion_time;
	}
}

void ConfigureCoScalingInitialConcentrations(double ca_conc,double alk_conc,double so4_conc)
{
	INITIAL_CA_CONC_MOL_PER_M3 = std::max(0.0,ca_conc);
	INITIAL_ALK_CONC_MOL_PER_M3 = std::max(0.0,alk_conc);
	INITIAL_SO4_CONC_MOL_PER_M3 = std::max(0.0,so4_conc);
}

void ConfigureCoScalingMolarVolumes(double calcite_molar_volume,double gypsum_molar_volume)
{
	if (calcite_molar_volume>0.0){CALCITE_MOLAR_VOLUME = calcite_molar_volume;}
	if (gypsum_molar_volume>0.0){GYPSUM_MOLAR_VOLUME = gypsum_molar_volume;}
}

void EnableCoScalingResponseSurfaceMode(bool enable)
{
	USE_COSCALING_RESPONSE_SURFACE = enable;
}

void ConfigureGypsumCalciteTimeFunctions(double calcite_fast1_amplitude,double calcite_fast1_rate,
		double calcite_fast2_amplitude,double calcite_fast2_rate,double calcite_linear_rate,
		double gypsum_fast1_amplitude,double gypsum_fast1_rate,
		double gypsum_fast2_amplitude,double gypsum_fast2_rate,double gypsum_linear_rate)
{
	FIXED_CALCITE_FAST1_AMPLITUDE = calcite_fast1_amplitude;
	FIXED_CALCITE_FAST1_RATE = std::max(0.0,calcite_fast1_rate);
	FIXED_CALCITE_FAST2_AMPLITUDE = calcite_fast2_amplitude;
	FIXED_CALCITE_FAST2_RATE = std::max(0.0,calcite_fast2_rate);
	FIXED_CALCITE_LINEAR_RATE = calcite_linear_rate;
	FIXED_GYPSUM_FAST1_AMPLITUDE = gypsum_fast1_amplitude;
	FIXED_GYPSUM_FAST1_RATE = std::max(0.0,gypsum_fast1_rate);
	FIXED_GYPSUM_FAST2_AMPLITUDE = gypsum_fast2_amplitude;
	FIXED_GYPSUM_FAST2_RATE = std::max(0.0,gypsum_fast2_rate);
	FIXED_GYPSUM_LINEAR_RATE = gypsum_linear_rate;
}

void EnableGypsumCalciteTimeFunctionMode(bool enable)
{
	USE_GYPSUM_CALCITE_TIME_FUNCTIONS = enable;
}

bool IsCoScalingModeEnabled()
{
	return USE_COSCALING_RESPONSE_SURFACE;
}

bool IsGypsumCalciteTimeFunctionModeEnabled()
{
	return USE_GYPSUM_CALCITE_TIME_FUNCTIONS;
}

bool IsTwoMineralModeEnabled()
{
	return IsCoScalingModeEnabled() || IsGypsumCalciteTimeFunctionModeEnabled();
}

static std::string Trim(const std::string& text)
{
	size_t first = text.find_first_not_of(" \t\r\n");
	if (first==std::string::npos){return "";}
	size_t last = text.find_last_not_of(" \t\r\n");
	return text.substr(first,last-first+1);
}

static std::vector<std::string> SplitCSVLine(const std::string& line)
{
	std::vector<std::string> fields;
	std::string field;
	std::stringstream ss(line);
	while (std::getline(ss,field,',')){
		fields.push_back(Trim(field));
	}
	return fields;
}

static bool ParseFiniteDouble(const std::string& text,double& value)
{
	char* end_ptr = NULL;
	const char* c_text = text.c_str();
	double parsed = std::strtod(c_text,&end_ptr);
	if (end_ptr==c_text || (end_ptr!=NULL && *end_ptr!='\0') || !std::isfinite(parsed)){
		return false;
	}
	value = parsed;
	return true;
}

static bool ReadCSVValue(const std::vector<std::string>& fields,
                         const std::map<std::string,int>& header_index,
                         const std::string& name,int line_no,double& value)
{
	std::map<std::string,int>::const_iterator it = header_index.find(name);
	if (it==header_index.end()){
		cout << "ERROR in LoadCoScalingResponseSurfaceCSV: missing CSV column " << name << endl;
		return false;
	}
	int index = it->second;
	if (index<0 || index>=(int)fields.size()){
		cout << "ERROR in LoadCoScalingResponseSurfaceCSV: missing value for column "
		     << name << " at line " << line_no << endl;
		return false;
	}
	if (!ParseFiniteDouble(fields[index],value)){
		cout << "ERROR in LoadCoScalingResponseSurfaceCSV: invalid numeric value for column "
		     << name << " at line " << line_no << ": " << fields[index] << endl;
		return false;
	}
	return true;
}

bool LoadCoScalingResponseSurfaceCSV(const std::string& path)
{
	std::ifstream input(path.c_str());
	if (!input.is_open()){
		cout << "ERROR in LoadCoScalingResponseSurfaceCSV: cannot open " << path << endl;
		return false;
	}
	std::string header_line;
	if (!std::getline(input,header_line)){
		cout << "ERROR in LoadCoScalingResponseSurfaceCSV: empty CSV file " << path << endl;
		return false;
	}
	std::vector<std::string> headers = SplitCSVLine(header_line);
	std::map<std::string,int> header_index;
	for (size_t i=0;i<headers.size();i++){
		header_index[headers[i]] = (int)i;
	}
	const char* required_columns[] = {
		"R",
		"calcite_Pinf","calcite_w","calcite_a10","calcite_a2",
		"gypsum_Pinf","gypsum_w","gypsum_a10","gypsum_a2"
	};
	for (size_t i=0;i<sizeof(required_columns)/sizeof(required_columns[0]);i++){
		if (header_index.find(required_columns[i])==header_index.end()){
			cout << "ERROR in LoadCoScalingResponseSurfaceCSV: missing CSV column "
			     << required_columns[i] << endl;
			return false;
		}
	}

	std::vector<CoScalingSurfaceRow> rows;
	std::string line;
	int line_no = 1;
	while (std::getline(input,line)){
		line_no++;
		if (Trim(line).empty()){continue;}
		std::vector<std::string> fields = SplitCSVLine(line);
		CoScalingSurfaceRow row;
		if (!ReadCSVValue(fields,header_index,"R",line_no,row.R) ||
		    !ReadCSVValue(fields,header_index,"calcite_Pinf",line_no,row.calcite_Pinf) ||
		    !ReadCSVValue(fields,header_index,"calcite_w",line_no,row.calcite_w) ||
		    !ReadCSVValue(fields,header_index,"calcite_a10",line_no,row.calcite_a10) ||
		    !ReadCSVValue(fields,header_index,"calcite_a2",line_no,row.calcite_a2) ||
		    !ReadCSVValue(fields,header_index,"gypsum_Pinf",line_no,row.gypsum_Pinf) ||
		    !ReadCSVValue(fields,header_index,"gypsum_w",line_no,row.gypsum_w) ||
		    !ReadCSVValue(fields,header_index,"gypsum_a10",line_no,row.gypsum_a10) ||
		    !ReadCSVValue(fields,header_index,"gypsum_a2",line_no,row.gypsum_a2)){
			return false;
		}
		if (row.R<=0.0){
			cout << "ERROR in LoadCoScalingResponseSurfaceCSV: R must be positive at line "
			     << line_no << endl;
			return false;
		}
		if (row.calcite_a10<0.0 || row.calcite_a2<0.0 ||
		    row.gypsum_a10<0.0 || row.gypsum_a2<0.0){
			cout << "ERROR in LoadCoScalingResponseSurfaceCSV: a10 and a2 must be >= 0 at line "
			     << line_no << endl;
			return false;
		}
		if (row.calcite_Pinf>0.0){
			cout << "WARNING in LoadCoScalingResponseSurfaceCSV: calcite_Pinf is positive at line "
			     << line_no << " (positive denotes dissolution in code convention)" << endl;
		}
		if (row.gypsum_Pinf>0.0){
			cout << "WARNING in LoadCoScalingResponseSurfaceCSV: gypsum_Pinf is positive at line "
			     << line_no << " (positive denotes dissolution in code convention)" << endl;
		}
		row.calcite_w = std::max(0.0,std::min(1.0,row.calcite_w));
		row.gypsum_w = std::max(0.0,std::min(1.0,row.gypsum_w));
		if (!rows.empty() && row.R<=rows.back().R){
			cout << "ERROR in LoadCoScalingResponseSurfaceCSV: R values must be strictly sorted ascending; line "
			     << line_no << " has R=" << row.R << " after R=" << rows.back().R << endl;
			return false;
		}
		rows.push_back(row);
	}
	if (rows.size()<2){
		cout << "ERROR in LoadCoScalingResponseSurfaceCSV: response surface must contain at least 2 R rows" << endl;
		return false;
	}
	COSCALING_RESPONSE_SURFACE = rows;
	COSCALING_WARNED_R_LOW = false;
	COSCALING_WARNED_R_HIGH = false;
	cout << "Loaded co-scaling response surface: rows=" << rows.size()
	     << " R_min=" << rows.front().R
	     << " R_max=" << rows.back().R << endl;
	return true;
}

int GetCoScalingResponseSurfaceRowCount()
{
	return (int)COSCALING_RESPONSE_SURFACE.size();
}

double GetCoScalingResponseSurfaceMinR()
{
	if (COSCALING_RESPONSE_SURFACE.empty()){return 0.0;}
	return COSCALING_RESPONSE_SURFACE.front().R;
}

double GetCoScalingResponseSurfaceMaxR()
{
	if (COSCALING_RESPONSE_SURFACE.empty()){return 0.0;}
	return COSCALING_RESPONSE_SURFACE.back().R;
}

bool GetCoScalingResponseSurfaceRow(int index,CoScalingSurfaceRow& row)
{
	if (index<0 || index>=(int)COSCALING_RESPONSE_SURFACE.size()){return false;}
	row = COSCALING_RESPONSE_SURFACE[(size_t)index];
	return true;
}

static double ClampResponseSurfaceR(double R)
{
	if (COSCALING_RESPONSE_SURFACE.empty()){return std::max(R,R_EPS);}
	double positive_R = std::max(R,R_EPS);
	double min_R = COSCALING_RESPONSE_SURFACE.front().R;
	double max_R = COSCALING_RESPONSE_SURFACE.back().R;
	if (positive_R<min_R){
		if (!COSCALING_WARNED_R_LOW){
			cout << "WARNING in co-scaling chemistry: R=" << positive_R
			     << " is below response surface range; clamping to " << min_R << endl;
			COSCALING_WARNED_R_LOW = true;
		}
		return min_R;
	}
	if (positive_R>max_R){
		if (!COSCALING_WARNED_R_HIGH){
			cout << "WARNING in co-scaling chemistry: R=" << positive_R
			     << " is above response surface range; clamping to " << max_R << endl;
			COSCALING_WARNED_R_HIGH = true;
		}
		return max_R;
	}
	return positive_R;
}

static size_t FindInterpolationLowerIndex(double R)
{
	if (COSCALING_RESPONSE_SURFACE.size()<2){return 0;}
	double clamped_R = ClampResponseSurfaceR(R);
	if (clamped_R<=COSCALING_RESPONSE_SURFACE.front().R){return 0;}
	for (size_t i=0;i+1<COSCALING_RESPONSE_SURFACE.size();i++){
		if (clamped_R>=COSCALING_RESPONSE_SURFACE[i].R &&
		    clamped_R<=COSCALING_RESPONSE_SURFACE[i+1].R){
			return i;
		}
	}
	return COSCALING_RESPONSE_SURFACE.size()-2;
}

static double InterpolationFractionLogR(double R,size_t lower_index)
{
	if (COSCALING_RESPONSE_SURFACE.empty()){return 0.0;}
	double clamped_R = ClampResponseSurfaceR(R);
	const CoScalingSurfaceRow& lo = COSCALING_RESPONSE_SURFACE[lower_index];
	const CoScalingSurfaceRow& hi = COSCALING_RESPONSE_SURFACE[lower_index+1];
	double x = std::log(clamped_R);
	double x0 = std::log(std::max(lo.R,R_EPS));
	double x1 = std::log(std::max(hi.R,R_EPS));
	if (x1==x0){return 0.0;}
	return std::max(0.0,std::min(1.0,(x-x0)/(x1-x0)));
}

double InterpolateLogLinearParameter(const std::vector<CoScalingSurfaceRow>& rows,double R,
		double CoScalingSurfaceRow::*parameter_member)
{
	if (rows.empty()){return 0.0;}
	if (rows.size()==1){return std::max(0.0,rows[0].*parameter_member);}
	double positive_R = std::max(R,R_EPS);
	double min_R = rows.front().R;
	double max_R = rows.back().R;
	double clamped_R = std::min(std::max(positive_R,min_R),max_R);
	size_t lower_index = 0;
	for (size_t i=0;i+1<rows.size();i++){
		if (clamped_R>=rows[i].R && clamped_R<=rows[i+1].R){
			lower_index = i;
			break;
		}
	}
	const CoScalingSurfaceRow& lo = rows[lower_index];
	const CoScalingSurfaceRow& hi = rows[lower_index+1];
	double y0 = std::max(0.0,lo.*parameter_member);
	double y1 = std::max(0.0,hi.*parameter_member);
	if (y0==0.0 && y1==0.0){return 0.0;}
	y0 = std::max(y0,R_EPS);
	y1 = std::max(y1,R_EPS);
	double x = std::log(clamped_R);
	double x0 = std::log(std::max(lo.R,R_EPS));
	double x1 = std::log(std::max(hi.R,R_EPS));
	double f = (x1==x0)? 0.0 : std::max(0.0,std::min(1.0,(x-x0)/(x1-x0)));
	return std::exp(std::log(y0) + f*(std::log(y1)-std::log(y0)));
}

static double InterpolateLinearParameter(double R,double CoScalingSurfaceRow::*parameter_member)
{
	if (COSCALING_RESPONSE_SURFACE.empty()){return 0.0;}
	if (COSCALING_RESPONSE_SURFACE.size()==1){return COSCALING_RESPONSE_SURFACE[0].*parameter_member;}
	size_t lower_index = FindInterpolationLowerIndex(R);
	double f = InterpolationFractionLogR(R,lower_index);
	const CoScalingSurfaceRow& lo = COSCALING_RESPONSE_SURFACE[lower_index];
	const CoScalingSurfaceRow& hi = COSCALING_RESPONSE_SURFACE[lower_index+1];
	return (lo.*parameter_member) + f*((hi.*parameter_member)-(lo.*parameter_member));
}

static double InterpolateSignedPinf(double R,double CoScalingSurfaceRow::*parameter_member)
{
	if (COSCALING_RESPONSE_SURFACE.empty()){return 0.0;}
	if (COSCALING_RESPONSE_SURFACE.size()==1){return COSCALING_RESPONSE_SURFACE[0].*parameter_member;}
	size_t lower_index = FindInterpolationLowerIndex(R);
	double f = InterpolationFractionLogR(R,lower_index);
	const CoScalingSurfaceRow& lo = COSCALING_RESPONSE_SURFACE[lower_index];
	const CoScalingSurfaceRow& hi = COSCALING_RESPONSE_SURFACE[lower_index+1];
	double p0 = lo.*parameter_member;
	double p1 = hi.*parameter_member;
	double sign = (p0<0.0 || p1<0.0)? -1.0 : 1.0;
	double y0 = std::fabs(p0);
	double y1 = std::fabs(p1);
	if (y0==0.0 && y1==0.0){return 0.0;}
	y0 = std::max(y0,R_EPS);
	y1 = std::max(y1,R_EPS);
	double magnitude = std::exp(std::log(y0) + f*(std::log(y1)-std::log(y0)));
	return sign*magnitude;
}

double EvaluateRationalMineralLaw(double t,double Pinf,double w,double a10,double a2)
{
	if (t<=0.0){return 0.0;}
	double t_nonnegative = std::max(0.0,t);
	double w_clamped = std::max(0.0,std::min(1.0,w));
	double high_order = std::pow(1.0 + std::max(0.0,a10)*t_nonnegative,-1.0/9.0);
	double low_order = 1.0/(1.0 + std::max(0.0,a2)*t_nonnegative);
	double bracket = 1.0 - w_clamped*high_order - (1.0 - w_clamped)*low_order;
	return Pinf*bracket;
}

double GetCumulativeMineralVolumeChangeForMineral(const std::string& mineral_name,double t,double R)
{
	if (COSCALING_RESPONSE_SURFACE.empty()){return 0.0;}
	double Pinf = 0.0;
	double w = 0.0;
	double a10 = 0.0;
	double a2 = 0.0;
	if (mineral_name=="calcite"){
		Pinf = InterpolateSignedPinf(R,&CoScalingSurfaceRow::calcite_Pinf);
		w = InterpolateLinearParameter(R,&CoScalingSurfaceRow::calcite_w);
		a10 = InterpolateLogLinearParameter(COSCALING_RESPONSE_SURFACE,R,&CoScalingSurfaceRow::calcite_a10);
		a2 = InterpolateLogLinearParameter(COSCALING_RESPONSE_SURFACE,R,&CoScalingSurfaceRow::calcite_a2);
	}
	else if (mineral_name=="gypsum"){
		Pinf = InterpolateSignedPinf(R,&CoScalingSurfaceRow::gypsum_Pinf);
		w = InterpolateLinearParameter(R,&CoScalingSurfaceRow::gypsum_w);
		a10 = InterpolateLogLinearParameter(COSCALING_RESPONSE_SURFACE,R,&CoScalingSurfaceRow::gypsum_a10);
		a2 = InterpolateLogLinearParameter(COSCALING_RESPONSE_SURFACE,R,&CoScalingSurfaceRow::gypsum_a2);
	}
	else{
		cout << "WARNING in GetCumulativeMineralVolumeChangeForMineral: unknown mineral "
		     << mineral_name << endl;
		return 0.0;
	}
	return EvaluateRationalMineralLaw(t,Pinf,w,a10,a2);
}

double GetInitialParticleChemistryR(double representative_volume)
{
	double alkalinity_moles = INITIAL_ALK_CONC_MOL_PER_M3*std::max(0.0,representative_volume);
	double sulfate_moles = INITIAL_SO4_CONC_MOL_PER_M3*std::max(0.0,representative_volume);
	return alkalinity_moles/std::max(sulfate_moles,R_EPS);
}

MultiMineralVolumeChange ComputeCoScalingParticleSegmentMineralVolumeChange(
		double t_particle_start,double t_particle_end,
		double particle_representative_volume,double aperture_height,
		double& ca_moles,double& alkalinity_moles,double& sulfate_moles,
		double& chemistry_R)
{
	MultiMineralVolumeChange result;
	if (!IsCoScalingModeEnabled() || COSCALING_RESPONSE_SURFACE.empty()){
		return result;
	}
	double t_start = std::max(0.0,t_particle_start);
	double t_end = std::max(t_start,t_particle_end);
	double R = alkalinity_moles/std::max(sulfate_moles,R_EPS);
	double R_used = ClampResponseSurfaceR(R);
	double Fc0 = GetCumulativeMineralVolumeChangeForMineral("calcite",t_start,R_used);
	double Fc1 = GetCumulativeMineralVolumeChangeForMineral("calcite",t_end,R_used);
	double Fg0 = GetCumulativeMineralVolumeChangeForMineral("gypsum",t_start,R_used);
	double Fg1 = GetCumulativeMineralVolumeChangeForMineral("gypsum",t_end,R_used);
	double scale = ComputeParticleVolumeScalingFactor(particle_representative_volume,aperture_height);
	double dV_calcite = (Fc1-Fc0)*scale;
	double dV_gypsum = (Fg1-Fg0)*scale;

	double n_calcite_precip = std::max(0.0,-dV_calcite/std::max(CALCITE_MOLAR_VOLUME,R_EPS));
	double n_gypsum_precip = std::max(0.0,-dV_gypsum/std::max(GYPSUM_MOLAR_VOLUME,R_EPS));
	double ca_requested = n_calcite_precip+n_gypsum_precip;
	double alk_requested = n_calcite_precip;
	double so4_requested = n_gypsum_precip;
	double factor = 1.0;
	if (ca_requested>0.0){factor = std::min(factor,std::max(0.0,ca_moles)/std::max(ca_requested,R_EPS));}
	if (alk_requested>0.0){factor = std::min(factor,std::max(0.0,alkalinity_moles)/std::max(alk_requested,R_EPS));}
	if (so4_requested>0.0){factor = std::min(factor,std::max(0.0,sulfate_moles)/std::max(so4_requested,R_EPS));}
	factor = std::max(0.0,std::min(1.0,factor));

	dV_calcite *= factor;
	dV_gypsum *= factor;
	n_calcite_precip *= factor;
	n_gypsum_precip *= factor;
	double ca_consumed = n_calcite_precip+n_gypsum_precip;
	double alkalinity_consumed = n_calcite_precip;
	double sulfate_consumed = n_gypsum_precip;
	ca_moles -= n_calcite_precip+n_gypsum_precip;
	alkalinity_moles -= n_calcite_precip;
	sulfate_moles -= n_gypsum_precip;
	ca_moles = std::max(0.0,ca_moles);
	alkalinity_moles = std::max(0.0,alkalinity_moles);
	sulfate_moles = std::max(0.0,sulfate_moles);
	chemistry_R = alkalinity_moles/std::max(sulfate_moles,R_EPS);
	if (CHEMISTRY_DEBUG_LOGGING){
		cout << "[coscale-consumption]"
		     << " R_used=" << R_used
		     << " ca_consumed=" << ca_consumed
		     << " alkalinity_consumed=" << alkalinity_consumed
		     << " sulfate_consumed=" << sulfate_consumed
		     << " availability_factor=" << factor
		     << " ca_remaining=" << ca_moles
		     << " alkalinity_remaining=" << alkalinity_moles
		     << " sulfate_remaining=" << sulfate_moles
		     << " R_particle=" << chemistry_R << endl;
	}

	result.calcite_volume = dV_calcite;
	result.gypsum_volume = dV_gypsum;
	result.total_volume = dV_calcite+dV_gypsum;
	result.R_used = R_used;
	return result;
}

static double EvaluateExponentialLinearMineralLaw(double t,double fast1_amplitude,double fast1_rate,
		double fast2_amplitude,double fast2_rate,double linear_rate)
{
	if (t<=0.0){return 0.0;}
	double t_nonnegative = std::max(0.0,t);
	double fast1_term = fast1_amplitude*(1.0-std::exp(-std::max(0.0,fast1_rate)*t_nonnegative));
	double fast2_term = fast2_amplitude*(1.0-std::exp(-std::max(0.0,fast2_rate)*t_nonnegative));
	return fast1_term + fast2_term + linear_rate*t_nonnegative;
}

MultiMineralVolumeChange ComputeGypsumCalciteParticleSegmentMineralVolumeChange(
		double t_particle_start,double t_particle_end,
		double particle_representative_volume,double aperture_height)
{
	MultiMineralVolumeChange result;
	if (!IsGypsumCalciteTimeFunctionModeEnabled()){
		return result;
	}
	double t_start = std::max(0.0,t_particle_start);
	double t_end = std::max(t_start,t_particle_end);
	double scale = ComputeParticleVolumeScalingFactor(particle_representative_volume,aperture_height);
	double Fc0 = EvaluateExponentialLinearMineralLaw(t_start,
			FIXED_CALCITE_FAST1_AMPLITUDE,FIXED_CALCITE_FAST1_RATE,
			FIXED_CALCITE_FAST2_AMPLITUDE,FIXED_CALCITE_FAST2_RATE,
			FIXED_CALCITE_LINEAR_RATE);
	double Fc1 = EvaluateExponentialLinearMineralLaw(t_end,
			FIXED_CALCITE_FAST1_AMPLITUDE,FIXED_CALCITE_FAST1_RATE,
			FIXED_CALCITE_FAST2_AMPLITUDE,FIXED_CALCITE_FAST2_RATE,
			FIXED_CALCITE_LINEAR_RATE);
	double Fg0 = EvaluateExponentialLinearMineralLaw(t_start,
			FIXED_GYPSUM_FAST1_AMPLITUDE,FIXED_GYPSUM_FAST1_RATE,
			FIXED_GYPSUM_FAST2_AMPLITUDE,FIXED_GYPSUM_FAST2_RATE,
			FIXED_GYPSUM_LINEAR_RATE);
	double Fg1 = EvaluateExponentialLinearMineralLaw(t_end,
			FIXED_GYPSUM_FAST1_AMPLITUDE,FIXED_GYPSUM_FAST1_RATE,
			FIXED_GYPSUM_FAST2_AMPLITUDE,FIXED_GYPSUM_FAST2_RATE,
			FIXED_GYPSUM_LINEAR_RATE);
	result.calcite_volume = (Fc1-Fc0)*scale;
	result.gypsum_volume = (Fg1-Fg0)*scale;
	result.total_volume = result.calcite_volume+result.gypsum_volume;
	result.R_used = 0.0;
	return result;
}

void WriteCoScalingResponseSurfaceSummary(const std::string& output_path)
{
	if (!IsCoScalingModeEnabled()){return;}
	std::string file_name = output_path + "/Output/response_surface_loaded_summary.txt";
	std::ofstream output(file_name.c_str(),std::ofstream::out);
	if (!output.is_open()){
		cout << "WARNING in WriteCoScalingResponseSurfaceSummary: cannot open "
		     << file_name << endl;
		return;
	}
	output << std::scientific;
	output << "mode coscaling_response_surface" << endl;
	output << "rows " << GetCoScalingResponseSurfaceRowCount() << endl;
	output << "R_min " << GetCoScalingResponseSurfaceMinR() << endl;
	output << "R_max " << GetCoScalingResponseSurfaceMaxR() << endl;
	output << "initial_Ca_mol_per_m3 " << INITIAL_CA_CONC_MOL_PER_M3 << endl;
	output << "initial_alkalinity_mol_per_m3 " << INITIAL_ALK_CONC_MOL_PER_M3 << endl;
	output << "initial_SO4_mol_per_m3 " << INITIAL_SO4_CONC_MOL_PER_M3 << endl;
	output << "calcite_molar_volume_m3_per_mol " << CALCITE_MOLAR_VOLUME << endl;
	output << "gypsum_molar_volume_m3_per_mol " << GYPSUM_MOLAR_VOLUME << endl;
	output.close();
}

// PHREEQC-derived chemistry functions.
// The default law is a legacy two-exponential cumulative DeltaV(t). The
// precipitation benchmark activates the rational law below through
// RST_CHEM_MODE=rational_precipitation:
// F_ref(t) = Pinf * [1 - w*(1+a10*t)^(-1/9) - (1-w)*(1+a2*t)^(-1)].
// Pinf is signed. Negative F_ref denotes mineral precipitation and therefore
// decreases aperture through the unchanged volume-to-aperture map.
double GetCumulativeMineralVolumeChange(double t_particle)
{
	if (t_particle<=0.0){return 0.0;}
	double t = std::max(0.0,t_particle);
	if (USE_RATIONAL_PRECIPITATION_LAW){
		double high_order = std::pow(1.0 + RATIONAL_PRECIP_A10_RATE*t,-1.0/9.0);
		double low_order = 1.0/(1.0 + RATIONAL_PRECIP_A2_RATE*t);
		double bracket = 1.0 - RATIONAL_PRECIP_WEIGHT*high_order
			- (1.0 - RATIONAL_PRECIP_WEIGHT)*low_order;
		return RATIONAL_PRECIP_PINF*bracket;
	}
	double fast1_amplitude = DELTA_V_FAST1_AMPLITUDE;
	double fast1_rate = std::max(0.0,DELTA_V_FAST1_RATE);
	double fast2_amplitude = DELTA_V_FAST2_AMPLITUDE;
	double fast2_rate = std::max(0.0,DELTA_V_FAST2_RATE);
	double slow_linear_rate = DELTA_V_SLOW_LINEAR_RATE;
	double fast1_term = fast1_amplitude*(1.0-std::exp(-fast1_rate*t));
	double fast2_term = fast2_amplitude*(1.0-std::exp(-fast2_rate*t));
	double slow_term = slow_linear_rate*t;
	return fast1_term + fast2_term + slow_term;
}

// Particle-specific volume scaling relative to the PHREEQC reference water:
// scale = V_particle / Vref by default. If Vref is the total injected solution
// volume and particles have equal representative volumes, each particle carries
// weight 1/Np. Optional correction flags modify this default only when enabled.
double ComputeParticleVolumeScalingFactor(double particle_representative_volume,double aperture_height)
{
	if (particle_representative_volume<=0.0){return 0.0;}
	double reference_volume = DELTA_V_REFERENCE_WATER_VOLUME;
	if (reference_volume<=0.0){return 0.0;}
	double scale = particle_representative_volume/reference_volume;
	if (USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR){
		if (aperture_height<=0.0){return 0.0;}
		double diffusion_argument = EFFECTIVE_DIFFUSION_COEFFICIENT*EFFECTIVE_DIFFUSION_TIME;
		if (diffusion_argument<0.0){diffusion_argument = 0.0;}
		double effective_diffusion_height_factor = std::sqrt(diffusion_argument)/aperture_height;
		scale *= effective_diffusion_height_factor;
	}
	if (!USE_VP_WIDTH_CORRECTION){
		return scale;
	}
	if (aperture_height<=0.0 || FRACTURE_OUT_OF_PLANE_THICKNESS<=0.0){return 0.0;}
	double width_correction = std::cbrt(particle_representative_volume)/
		(particle_representative_volume*aperture_height*FRACTURE_OUT_OF_PLANE_THICKNESS);
	return scale*width_correction;
}

double ComputeParticleSegmentMineralVolumeChange(double t_particle_start,double t_particle_end,
		double particle_representative_volume,double aperture_height)
{
	// Segment chemistry contribution:
	// F_ref(t) is a fixed PHREEQC reference cumulative mineral-volume law.
	// DeltaV_particle = DeltaV_ref * V_particle / Vref by default. If Vref is
	// the total injected solution volume and particles have equal representative
	// volumes, each particle carries weight 1/Np.
	double t_start = std::max(0.0,t_particle_start);
	double t_end = std::max(t_start,t_particle_end);
	double delta_v_ref =
		GetCumulativeMineralVolumeChange(t_end)-GetCumulativeMineralVolumeChange(t_start);
	double scale = ComputeParticleVolumeScalingFactor(particle_representative_volume,aperture_height);
	return delta_v_ref*scale;
}

double ComputeApertureChangeFromMineralVolume(double mineral_volume_change,double segment_length)
{
	// Geometry mapping for a 2D segment with the configured out-of-plane
	// thickness and symmetric two-wall dissolution/precipitation.
	if (segment_length<=0.0){return 0.0;}
	return mineral_volume_change/(segment_length*FRACTURE_OUT_OF_PLANE_THICKNESS*2.0);
}

double ClampApertureToMinimumThreshold(double aperture_value) // Modified by WZ on 10/04/2026
{
	// Numerical safeguard for aperture updates:
	// 1. protect the model from erroneous negative aperture values caused by
	//    overshoot or accumulated update errors;
	// 2. enforce a minimum positive threshold, so aperture cannot smoothly
	//    approach zero through a sequence of tiny positive values. With
	//    MINIMUM_FRACTURE_APERTURE > 0, the aperture either stays above the
	//    threshold or is clamped directly to zero when the update crosses zero.
	double clamped_aperture = std::max(0.0,aperture_value);
	if (clamped_aperture>0.0 && clamped_aperture<MINIMUM_FRACTURE_APERTURE){
		clamped_aperture = MINIMUM_FRACTURE_APERTURE;
	}
	return clamped_aperture;
}
// Not used in V4
double UpdateReactiveConcentration(double concentration_in,double residence_time)
{
	if (concentration_in<=0.0){return 0.0;}
	if (residence_time<=0.0){return concentration_in;}
	double concentration_out = concentration_in*std::exp(-REACTIVE_CONCENTRATION_DECAY*residence_time);
	if (concentration_out<0.0){concentration_out = 0.0;}
	if (concentration_out<1.0E-20){concentration_out = 0.0;}
	return concentration_out;
}
// Not used in V4
ChemistryStepResult EvaluateReactiveStep(double concentration_in,double residence_time,double particle_representative_volume,double segment_length,double traversed_length)
{
	ChemistryStepResult result;
	if (concentration_in<=0.0){
		// Zero-concentration particles remain transport-active if the caller keeps
		// moving them, but they no longer modify geometry.
		result.concentration_out = 0.0;
		result.geometry_active = false;
		return result;
	}
	if (residence_time<=0.0 || segment_length<=0.0 || traversed_length<=0.0){
		// Assumption: if no finite segment fraction is traversed during the update
		// interval, neither concentration nor geometry is changed.
		result.concentration_out = concentration_in;
		result.geometry_active = true;
		return result;
	}
	result.concentration_out = UpdateReactiveConcentration(concentration_in,residence_time);
	result.geometry_active = (result.concentration_out>0.0);
	// Mass conservation is enforced by converting the loss of particle-carried
	// reactive concentration into reacted moles over the dynamic particle-carried
	// fluid volume assigned at injection from the instantaneous inlet flux. The
	// same reacted moles are then mapped to mineral volume change through the
	// stoichiometric ratio and mineral molar volume.
	double delta_concentration = concentration_in-result.concentration_out;
	if (delta_concentration<0.0){delta_concentration = 0.0;}
	if (particle_representative_volume<0.0){particle_representative_volume = 0.0;}
	result.reacted_reactive_moles = delta_concentration*particle_representative_volume;
	result.mineral_moles_changed = result.reacted_reactive_moles*REACTIVE_TO_MINERAL_STOICH;
	result.mineral_volume_change = result.mineral_moles_changed*MINERAL_MOLAR_VOLUME;
	double capped_traversed_length = std::min(std::max(traversed_length,0.0),segment_length);
	result.traversed_fraction = capped_traversed_length/segment_length;
	double affected_length = std::max(capped_traversed_length,EPSILON);
	// local_aperture_change is the aperture increment over only the traversed
	// fraction of the fracture. segment_aperture_change is the equivalent
	// segment-averaged increment applied by this code, because the current data
	// model stores one aperture value per segment rather than a sub-segment field.
	result.local_aperture_change = result.mineral_volume_change/(affected_length*FRACTURE_OUT_OF_PLANE_THICKNESS);
	result.segment_aperture_change = result.traversed_fraction*result.local_aperture_change;
	return result;
}
