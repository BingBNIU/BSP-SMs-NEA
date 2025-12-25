#pragma once
#include<vector>
#include<math.h>
#include <iostream>     
#include <algorithm>    
#include <Eigen/Dense>
#include "KmeansPP.h"
#include "./UtilRBFN.h"



typedef std::vector<double> datapoint;
typedef enum { rbfntOneSigmaPerCentre = 0, rbfntOneSigmaPerDir = 1, cubic = 2 } rbfnType;//决定基函数种类
class RBFNetwork
{
public:
	RBFNetwork();
	RBFNetwork(int dim,const std::vector<datapoint>& training_data, const std::vector<double>& training_values);
	RBFNetwork(const std::vector<datapoint>& training_data, const std::vector<double>& training_values,
		const std::vector<datapoint>& testing_data, const std::vector<double>& testing_values);
	~RBFNetwork(void);

	void reset();

	/* Start Training the Radial Basis Function network
		Takes the number of RBF centroids, the learning rate, the number of iteration and a print flag as input
		Saves the output model to be used in testing and single predictions
		return accuracy and mse (by reference)
		*/
	tFitness training(int num_rbf_units, double learning_rate, int num_iterations, bool print_flag = false);
	//tFitness training(int num_rbf_units, double learning_rate, int num_iterations, tFitness toll, bool print_flag = false);

	/* Start Testing the RBF Network to make sure it's not overfitting
		(Should be done after training) */
	void testing(const std::vector<datapoint>& testing_data, const std::vector<tFitness>& testing_values);


	/* Predict a single data point*/
	tFitness predictValue(const datapoint& data_point);

	//TODO
	//void saveModel();
	//void loadModel();


	vector<double>LB;
	vector<double>UB;

	vector<double> bestData;
	int sameCount;
	double bestFit;
	std::vector<datapoint> training_data;
	std::vector<double> training_values;
	std::vector<datapoint> testing_data;
	std::vector<double> testing_values;
	double sqrdistance(const datapoint& a, const datapoint& b);

private:
	Eigen::VectorXd weights;
	rbfnType type;
	std::vector<double> sigma;
	std::vector< std::vector<tFitness> > hxc;
	std::vector<tFitness> layer2_weights;
	std::vector<datapoint> rbf_centroids;
	//std::vector<double>total_centroids_dist;

	// Random Number seed devices/engines/distributions
	std::random_device rd;
	std::default_random_engine random_engine;
	std::uniform_real_distribution<double> random_real_gen;//生成随机浮点数

	void build_hxc();
	void initSigma();

	double sqrdistance_sigmadir(const datapoint& a, const datapoint& b);
	double sqrdistance_sigmadir_center(const datapoint& a, const datapoint& b, const int centroidIndex);
	tFitness basisFunction(const datapoint& data_point, const int centroidIndex);

};



