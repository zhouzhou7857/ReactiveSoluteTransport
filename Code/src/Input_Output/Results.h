/*
 * Results.h
 *
 *  Created on: Jun 29, 2012
 *      Author: delphine
 */

#ifndef RESULTS_H_
#define RESULTS_H_

#include "../Input_Output/Parameters.h"
#include "../Utilitaries/Structures.h"
#include <map>
#include <string>
#include <vector>


class Results{
public:
	int Nt;	// number of time steps for results post-processing
	double t_min,t_max;	// minimum and maximum times for results post-processing
	const std::vector<double>* arrival_times;	// arrival times
	std::map<double,int> cum_dist_times;	//<arrival time,number of particles arrived before this time>
	std::map<double,double> pdf_part;	//<arrival time,number of particles arrived before this time>
public:
	Results(){Nt=0;t_min=0.0;t_max=0.0;arrival_times=NULL;};
	virtual ~Results(){};
	Results(const std::vector<double>&,Parameters);
	void post_processing();
	void writing(std::string);
	void writing(std::string,int);
};

pointcpp<double> ReadCoordinates(std::string);

#endif /* RESULTS_H_ */
