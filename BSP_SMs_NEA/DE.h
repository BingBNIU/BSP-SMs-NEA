#pragma once
#include<vector>
#include<math.h>
#include <iostream>     
#include <algorithm>
#include<time.h>
#include"RBFNetwork.h"

#include <boost/random.hpp>
#include <boost/random/uniform_int.hpp>
#include <boost/random/cauchy_distribution.hpp>
#include <boost/random/normal_distribution.hpp>
#include <boost/random/uniform_real.hpp>
#include <ctime>
//using namespace std;
/*
struct individual_fitness
{
	datapoint in;
	datapoint shift;
	tFitness fit_shift;
	tFitness fit;
	double distance;//根据目标个体不同而更新
	int label;//mean shift 聚类时有用
};*/
class DE
{
public:
	DE();
	DE(int PNum,int itr, int dim, const int alpha, const double CR, const double F, vector<double> low, vector<double>  up, RBFNetwork* rbfn);
	~DE();


	std::vector<struct individual_fitness>  P;//
	
	
	int alpha;//变异种群大小
	double CR;//变异率
	double F;
	vector<double> low = { -100 };    //每一个维度的上限	
	vector<double>  up = { 100 };     //每一个维度的下限
	RBFNetwork* rbfn;
	int dim;
	int PNum;
	int itr;

	datapoint getBest(boost::mt19937& generator, int dim);

private:
	//double RandReal(double floor, double ceil);//	取一个随机实数
	//double RandInt(int left, int right);//取一个随机整数
	void Init(boost::mt19937& generator);
	void CalculateFitness(std::vector<datapoint> &T);
	void ParentSelection(boost::mt19937& generator, vector<int>& index, std::vector<datapoint>& T);//挑选三个不同的父亲个体的索引
	void Mutation(boost::mt19937& generator, vector<int>& index, int i, int dim, std::vector<datapoint>& T);
	void BinCrossover(boost::mt19937& generator, int i, int dim, std::vector<datapoint> &T);
};


