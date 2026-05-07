#include "../Code/src/Chemistry/Chemistry.h"

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>

namespace {

const double VM_CALCITE = 3.69E-5;
const double VM_GYPSUM = 7.42E-5;

bool NearlyEqual(double lhs,double rhs,double relative_tolerance = 1.0E-10,double absolute_tolerance = 1.0E-18)
{
	const double scale = std::max(1.0,std::max(std::fabs(lhs),std::fabs(rhs)));
	return std::fabs(lhs-rhs)<=std::max(absolute_tolerance,relative_tolerance*scale);
}

void Require(bool condition,const std::string& message)
{
	if (!condition){
		std::cerr << "FAILED: " << message << std::endl;
		std::exit(1);
	}
}

void RequireNearlyEqual(const std::string& name,double actual,double expected,
                        double relative_tolerance = 1.0E-10,double absolute_tolerance = 1.0E-18)
{
	if (!NearlyEqual(actual,expected,relative_tolerance,absolute_tolerance)){
		std::cerr << "FAILED: " << name
		          << " actual=" << actual
		          << " expected=" << expected << std::endl;
		std::exit(1);
	}
}

void WriteSurfaceCSV(const std::string& path)
{
	std::ofstream output(path.c_str(),std::ofstream::out);
	output << "R,calcite_Pinf,calcite_w,calcite_a10,calcite_a2,gypsum_Pinf,gypsum_w,gypsum_a10,gypsum_a2\n";
	output << "1,-1e-6,0.2,1e-4,1e-2,-2e-6,0.3,2e-4,2e-2\n";
	output << "100,-1e-4,0.8,1e-2,1,-2e-4,0.7,2e-2,2\n";
	output.close();
}

void WriteParticleSurfaceCSV(const std::string& path,double calcite_pinf,double gypsum_pinf)
{
	std::ofstream output(path.c_str(),std::ofstream::out);
	output << "R,calcite_Pinf,calcite_w,calcite_a10,calcite_a2,gypsum_Pinf,gypsum_w,gypsum_a10,gypsum_a2\n";
	output << "1," << calcite_pinf << ",0,0,1e12," << gypsum_pinf << ",0,0,1e12\n";
	output << "10," << calcite_pinf << ",0,0,1e12," << gypsum_pinf << ",0,0,1e12\n";
	output.close();
}

double ExpectedRational(double t,double Pinf,double w,double a10,double a2)
{
	return EvaluateRationalMineralLaw(t,Pinf,w,a10,a2);
}

} // namespace

int main()
{
	const std::string table_path = "/tmp/rst_coscaling_validation_surface.csv";
	WriteSurfaceCSV(table_path);

	ResetChemistryParametersToDefaults();
	Require(!IsCoScalingModeEnabled(),"co-scaling mode must be disabled after reset");
	Require(LoadCoScalingResponseSurfaceCSV(table_path),"load two-row response surface");
	EnableCoScalingResponseSurfaceMode(true);
	ConfigureMineralVolumeScaling(1.0);
	ConfigureCoScalingMolarVolumes(VM_CALCITE,VM_GYPSUM);

	Require(GetCoScalingResponseSurfaceRowCount()==2,"loaded row count is 2");
	RequireNearlyEqual("min R",GetCoScalingResponseSurfaceMinR(),1.0);
	RequireNearlyEqual("max R",GetCoScalingResponseSurfaceMaxR(),100.0);
	CoScalingSurfaceRow row0;
	CoScalingSurfaceRow row1;
	Require(GetCoScalingResponseSurfaceRow(0,row0),"fetch row 0");
	Require(GetCoScalingResponseSurfaceRow(1,row1),"fetch row 1");
	RequireNearlyEqual("row0 calcite_Pinf",row0.calcite_Pinf,-1.0E-6);
	RequireNearlyEqual("row0 calcite_w",row0.calcite_w,0.2);
	RequireNearlyEqual("row1 gypsum_a2",row1.gypsum_a2,2.0);

	const double t = 1000.0;
	RequireNearlyEqual("exact row calcite law",
		GetCumulativeMineralVolumeChangeForMineral("calcite",t,1.0),
		ExpectedRational(t,-1.0E-6,0.2,1.0E-4,1.0E-2));
	RequireNearlyEqual("exact row gypsum law",
		GetCumulativeMineralVolumeChangeForMineral("gypsum",t,100.0),
		ExpectedRational(t,-2.0E-4,0.7,2.0E-2,2.0));

	const double r_mid = 10.0;
	RequireNearlyEqual("midpoint calcite log-linear law",
		GetCumulativeMineralVolumeChangeForMineral("calcite",t,r_mid),
		ExpectedRational(t,-1.0E-5,0.5,1.0E-3,1.0E-1),
		1.0E-9,1.0E-18);
	RequireNearlyEqual("R below range clamps to min",
		GetCumulativeMineralVolumeChangeForMineral("calcite",t,1.0E-6),
		GetCumulativeMineralVolumeChangeForMineral("calcite",t,1.0));
	RequireNearlyEqual("R above range clamps to max",
		GetCumulativeMineralVolumeChangeForMineral("gypsum",t,1.0E6),
		GetCumulativeMineralVolumeChangeForMineral("gypsum",t,100.0));

	RequireNearlyEqual("F(0,R)=0",
		GetCumulativeMineralVolumeChangeForMineral("calcite",0.0,1.0),0.0);
	double previous = 0.0;
	for (int exponent=0; exponent<=8; exponent++){
		double ti = std::pow(10.0,(double)exponent);
		double value = GetCumulativeMineralVolumeChangeForMineral("calcite",ti,1.0);
		Require(value<=1.0E-18,"precipitation cumulative volume is non-positive");
		Require(value<=previous+1.0E-18,"precipitation law is monotonic non-increasing");
		previous = value;
	}
	RequireNearlyEqual("large-time law approaches Pinf",
		GetCumulativeMineralVolumeChangeForMineral("calcite",1.0E40,1.0),
		-1.0E-6,1.0E-3,1.0E-12);

	const std::string particle_table_path = "/tmp/rst_coscaling_particle_surface.csv";
	const double requested_calcite_moles = 0.02;
	const double requested_gypsum_moles = 0.03;
	WriteParticleSurfaceCSV(particle_table_path,
		-VM_CALCITE*requested_calcite_moles,
		-VM_GYPSUM*requested_gypsum_moles);
	ResetChemistryParametersToDefaults();
	ConfigureMineralVolumeScaling(1.0);
	ConfigureCoScalingMolarVolumes(VM_CALCITE,VM_GYPSUM);
	Require(LoadCoScalingResponseSurfaceCSV(particle_table_path),"load particle response surface");
	EnableCoScalingResponseSurfaceMode(true);

	double ca_moles = 0.20;
	double alk_moles = 0.10;
	double so4_moles = 0.10;
	double chemistry_R = alk_moles/so4_moles;
	MultiMineralVolumeChange change = ComputeCoScalingParticleSegmentMineralVolumeChange(
		0.0,1.0,1.0,1.0E-3,ca_moles,alk_moles,so4_moles,chemistry_R);
	double calcite_precip = std::max(0.0,-change.calcite_volume/VM_CALCITE);
	double gypsum_precip = std::max(0.0,-change.gypsum_volume/VM_GYPSUM);
	RequireNearlyEqual("calcite consumes alkalinity",alk_moles,0.10-calcite_precip,1.0E-9,1.0E-14);
	RequireNearlyEqual("gypsum consumes sulfate",so4_moles,0.10-gypsum_precip,1.0E-9,1.0E-14);
	RequireNearlyEqual("both minerals consume Ca",ca_moles,0.20-calcite_precip-gypsum_precip,1.0E-9,1.0E-14);
	RequireNearlyEqual("particle R updates",chemistry_R,alk_moles/std::max(so4_moles,1.0E-30),1.0E-12,1.0E-18);
	Require(ca_moles>=0.0 && alk_moles>=0.0 && so4_moles>=0.0,"particle moles remain nonnegative");

	CHEMISTRY_DEBUG_LOGGING = true;
	double debug_ca = 0.20;
	double debug_alk = 0.10;
	double debug_so4 = 0.10;
	double debug_R = debug_alk/debug_so4;
	std::ostringstream debug_capture;
	std::streambuf* original_cout_buffer = std::cout.rdbuf(debug_capture.rdbuf());
	ComputeCoScalingParticleSegmentMineralVolumeChange(
		0.0,1.0,1.0,1.0E-3,debug_ca,debug_alk,debug_so4,debug_R);
	std::cout.rdbuf(original_cout_buffer);
	CHEMISTRY_DEBUG_LOGGING = false;
	std::string debug_output = debug_capture.str();
	Require(debug_output.find("ca_consumed=")!=std::string::npos,
		"debug output includes consumed Ca");
	Require(debug_output.find("alkalinity_consumed=")!=std::string::npos,
		"debug output includes consumed alkalinity");
	Require(debug_output.find("sulfate_consumed=")!=std::string::npos,
		"debug output includes consumed sulfate");

	double cap_ca = 0.01;
	double cap_alk = 1.0;
	double cap_so4 = 1.0;
	double cap_R = cap_alk/cap_so4;
	MultiMineralVolumeChange capped = ComputeCoScalingParticleSegmentMineralVolumeChange(
		0.0,1.0,1.0,1.0E-3,cap_ca,cap_alk,cap_so4,cap_R);
	double capped_calcite_precip = std::max(0.0,-capped.calcite_volume/VM_CALCITE);
	double capped_gypsum_precip = std::max(0.0,-capped.gypsum_volume/VM_GYPSUM);
	RequireNearlyEqual("availability cap consumes available Ca",
		capped_calcite_precip+capped_gypsum_precip,0.01,1.0E-9,1.0E-12);
	RequireNearlyEqual("availability cap leaves Ca near zero",cap_ca,0.0,1.0E-9,1.0E-12);
	Require(cap_ca>=0.0 && cap_alk>=0.0 && cap_so4>=0.0,"availability cap leaves no negative moles");
	RequireNearlyEqual("cap scales calcite proportionally",
		capped_calcite_precip/capped_gypsum_precip,
		requested_calcite_moles/requested_gypsum_moles,1.0E-6,1.0E-12);

	std::map<int,double> total_by_segment;
	std::map<int,double> calcite_by_segment;
	std::map<int,double> gypsum_by_segment;
	calcite_by_segment[7] += -1.0E-9;
	total_by_segment[7] += -1.0E-9;
	gypsum_by_segment[7] += -2.0E-9;
	total_by_segment[7] += -2.0E-9;
	RequireNearlyEqual("calcite accumulator",calcite_by_segment[7],-1.0E-9);
	RequireNearlyEqual("gypsum accumulator",gypsum_by_segment[7],-2.0E-9);
	RequireNearlyEqual("total accumulator",total_by_segment[7],calcite_by_segment[7]+gypsum_by_segment[7]);

	ConfigureFractureOutOfPlaneThickness(2.0);
	Require(ComputeApertureChangeFromMineralVolume(-1.0E-9,10.0)<0.0,
		"negative mineral volume reduces aperture");
	Require(ComputeApertureChangeFromMineralVolume(1.0E-9,10.0)>0.0,
		"positive mineral volume increases aperture");
	RequireNearlyEqual("aperture formula unchanged",
		ComputeApertureChangeFromMineralVolume(-4.0E-9,10.0),
		-4.0E-9/(10.0*2.0*2.0));

	return 0;
}
