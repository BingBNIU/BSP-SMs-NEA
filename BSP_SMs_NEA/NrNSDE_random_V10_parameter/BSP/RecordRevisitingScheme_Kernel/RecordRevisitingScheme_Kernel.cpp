/*
 * RecordRevisitingScheme_Kernel.cpp
 *
 *  Created on: Jul 29, 2017
 *      Author: hting
 */
#include "../../BSP/RecordRevisitingScheme_Kernel/RecordRevisitingScheme_Kernel.h"

#include<stdio.h>
#include<stdio.h>
#include<stdlib.h>
#include<stdarg.h>
#include<malloc.h>
#include<math.h>
#include<time.h>
#include <iostream>
#include <iomanip>
#include "../../header.h"
#include "../SelectionStrategey_Kernel/Selection_Strategy.h"
using namespace std;

/************************************
 * 	Function: Search which node in the cluster tree that the input chromosome belongs to.
 * 			  The result will be saved into cur_Node.
 *
 * 	Input: 	  cur_Chromosome           (The input chromosome)
 *			  no_gene                  (the number of genes in each chromosome)
 *			  population_Tree          (The cluster tree)
 *			  cur_Node                 (The result node)
 *
 */
// v2: 一直找到叶节点
void RecordRevisiting_NodeSearch(double *cur_Chromosome, int no_gene, Cluster_Tree *population_Tree, Cluster_Node **cur_Node)
{
	double min_bound, max_bound;
	//============ Initialization     初始化cur_Interval
	Cluster_Tree_SearchInterval_Set(population_Tree);

	// 从根节点开始查找
	(*cur_Node) = NULL;
	(*cur_Node) = (*population_Tree).Root; 
	
	while ((*(*cur_Node)).pseudo_Dimension != -1)
	{
		min_bound = (*population_Tree).cur_Interval[(*(*cur_Node)).pseudo_Dimension][0];
		max_bound = (*population_Tree).cur_Interval[(*(*cur_Node)).pseudo_Dimension][1];

//		if((*cur_Chromosome)[(*(*cur_Node)).Dimension] < (*(*cur_Node)).Threshold)
		if(cur_Chromosome[(*(*cur_Node)).pseudo_Dimension] < (*(*cur_Node)).Threshold)
		{//visit the left node
			(*population_Tree).cur_Interval[(*(*cur_Node)).pseudo_Dimension][1] = (*(*cur_Node)).Threshold;
			(*cur_Node) = (*(*cur_Node)).Child_Left;
		}
		else
		{// visit the right node
			(*population_Tree).cur_Interval[(*(*cur_Node)).pseudo_Dimension][0] = (*(*cur_Node)).Threshold;
			(*cur_Node) = (*(*cur_Node)).Child_Right;
		}
	}
}
void Increas_No_Visit( Cluster_Node *cur_Node)
{
	Cluster_Node *tmp_Node = cur_Node;
	Max_No_Visit = (*tmp_Node).no_Visit + 1 > Max_No_Visit ?  (*tmp_Node).no_Visit + 1 : Max_No_Visit;//
	while(tmp_Node != NULL)
	{
		(*tmp_Node).no_Visit++;
		tmp_Node = (*tmp_Node).Parent;
	}
}
/****************************
 *
 *	Function: Update the cluster tree. It will insert the data into the cluster tree by calling cluster_Tree_Insertion
 *  		and maintain the tree path by calling NonRevisitingScheme Unconstraint Treepath(The treepath function will prune the tree).
 *	Input:  cur_NRS 			(The whole non-revisiting scheme)
 *			cur_Solution      	(The data)
 *			cur_Goodness  		(Fitness of the data)
 *
 */
//void NonRevisitingScheme_UnConstraint_Update(NonRevisitingScheme *cur_NRS, double *cur_Solution, double cur_Goodness)

/*查询新个体所属子区域是否被访问过，返回值为相应节点的访问次数
* 1.访问过的话根据新个体信息判断是否更新节点最佳值，并访问次数+1
* 2.未访问过分是否根节点的情况，插入新节点：访问次数visitTimes = 1
*/
int RecordRevisiting(double *cur_Chromosome, double cur_Chromonsome_Fitness,
		int no_gene, NonRevisitingScheme *cur_NRS, int *Current_ID, double **cur_Interval, vector<Selection_Strategy> &Select_Vector)
{
	double node_difference;
	Cluster_Node *cur_Node;
	int visitTimes = 0;
	RecordRevisiting_NodeSearch(cur_Chromosome, no_gene, &(*cur_NRS).Solution_Tree, &cur_Node);//寻找需要被操作的目标节点
	//计算cur_Chormosome与目标节点中最佳位置的区别，其中no_gene是目标函数维度数
	node_difference = Cluster_Node_Difference(cur_Node, cur_Chromosome, no_gene);
	if(node_difference == 0)//所属子区间已经被访问，根据当前节点信息更新目标节点
	{// the current node exist
	//	(*cur_Node).no_Visit++;
		Increas_No_Visit(cur_Node);
		visitTimes = (*cur_Node).no_Visit;

		// update, and store the best fitness value    
		if (cur_Chromonsome_Fitness > (*cur_Node).Optimal_Fitness)
		{
			(*cur_Node).Optimal_Fitness = cur_Chromonsome_Fitness;
		}
	}else//所属子区间未被访问，insert data
	{
		Cluster_Node *leaf_Node = cur_Node;
		double *cur_Data = cur_Chromosome;
		int i;
		int cur_Dimension = no_gene;//个体维度
		double cur_Fitness = cur_Chromonsome_Fitness;
		double interval_diff;

		//cur_Node is the parent node that need to insert 
		(*cur_NRS).Solution_Tree.no_Leaf++;//这个参数只记录有实际意义能代表个体的的节点数，复制过来的重复代表的不计入
		if(cur_Node == NULL)
			printf("NULL\n");
		// current node is root, then insert and replace it
		if((*leaf_Node).no_Visit == 0 && (*leaf_Node).Parent == NULL)
		{
			//============ Root Node
				++(*leaf_Node).no_Visit;
			for(i=0; i< cur_Dimension; ++i)
				(*leaf_Node).Optimal_Data[i] = cur_Data[i];
			(*leaf_Node).Optimal_Fitness = cur_Fitness;

			(*leaf_Node).ID_Parent = -1;
			(*leaf_Node).ID_Self = (*Current_ID);
			++(*Current_ID);
		}
		//note root node
		else
		{	//============ Not a Root Node

			for(i=0; i< cur_Dimension; ++i)
				if((*leaf_Node).Optimal_Data[i] != cur_Data[i] &&
				   ((*leaf_Node).Dimension == -1 || interval_diff < fabs((*leaf_Node).Optimal_Data[i] - cur_Data[i])))
				   //找差距最大的维度
				{
					(*leaf_Node).Dimension = i;
					(*leaf_Node).pseudo_Dimension = i;
					//Assume it is used in integer, Threshold = the critical line
					//选了个中间值做threshold，为了将所属子空间分为两份？
					(*leaf_Node).Threshold = ceil(0.5 * ((*leaf_Node).Optimal_Data[i] + cur_Data[i])) - 0.5;
					interval_diff = fabs((*leaf_Node).Optimal_Data[i] - cur_Data[i]);
				}

			(*leaf_Node).Child_Left = (Cluster_Node *)malloc(sizeof(Cluster_Node));
			(*leaf_Node).Child_Right = (Cluster_Node *)malloc(sizeof(Cluster_Node));

			Cluster_Node_Contruction(leaf_Node, (*leaf_Node).Child_Right, cur_Dimension);
			Cluster_Node_Contruction(leaf_Node, (*leaf_Node).Child_Left, cur_Dimension);

			if((*leaf_Node).Optimal_Data[(*leaf_Node).Dimension] < cur_Data[(*leaf_Node).Dimension])
			{
				for(i=0; i< cur_Dimension; ++i)
				{
					(*(*leaf_Node).Child_Left).Optimal_Data[i] = (*leaf_Node).Optimal_Data[i];
					(*(*leaf_Node).Child_Right).Optimal_Data[i] = cur_Data[i];
				}
				(*(*leaf_Node).Child_Left).Optimal_Fitness = (*leaf_Node).Optimal_Fitness;
				(*(*leaf_Node).Child_Right).Optimal_Fitness = cur_Fitness;

				(*(*leaf_Node).Child_Left).ID_Parent = (*(*leaf_Node).Child_Right).ID_Parent = (*leaf_Node).ID_Self;

				(*(*leaf_Node).Child_Left).ID_Self = (*Current_ID);
				(*(*leaf_Node).Child_Right).ID_Self = (*Current_ID) + 1;
				(*Current_ID) += 2;
			}
			else
			{
				for(i=0; i< cur_Dimension; ++i)
				{
					(*(*leaf_Node).Child_Left).Optimal_Data[i] = cur_Data[i];
					(*(*leaf_Node).Child_Right).Optimal_Data[i] = (*leaf_Node).Optimal_Data[i];
				}
				(*(*leaf_Node).Child_Left).Optimal_Fitness = cur_Fitness;
				(*(*leaf_Node).Child_Right).Optimal_Fitness = (*leaf_Node).Optimal_Fitness;

				(*(*leaf_Node).Child_Left).ID_Parent = (*(*leaf_Node).Child_Right).ID_Parent = (*leaf_Node).ID_Self;

				(*(*leaf_Node).Child_Left).ID_Self = (*Current_ID);
				(*(*leaf_Node).Child_Right).ID_Self = (*Current_ID) + 1;
				(*Current_ID) += 2;
			}
			//先判断左右子节点是否饱和，并将Dimension设为-1或-2，并将饱和的节点都设为-2
			NonRevisitingScheme_UnConstraint_TreePath(leaf_Node, (*cur_NRS).Solution_Tree.cur_Interval, &(*cur_NRS).Solution_Tree.no_Leaf, (*cur_NRS).Solution_Tree.no_Dimension);
			visitTimes = 1;
			Archive_Leaf(leaf_Node, Select_Vector);
		 }//	if((*leaf_Node).no_Visit == 0 && (*leaf_Node).Parent == NULL)
		if((*cur_NRS).Max_no_Leaf < (*cur_NRS).Solution_Tree.no_Leaf)
			(*cur_NRS).Max_no_Leaf = (*cur_NRS).Solution_Tree.no_Leaf;
	}//	if(node_difference == 0)
//	return node_difference;
	return visitTimes;
}
bool isSameIn(double* original_Data1, double* original_Data2,int dim)
{
	for (int i = 0; i < dim; i++)
		if (original_Data1[i] != original_Data2[i])
			return false;

	return true;
}
// 筛优
void UpdateTrainSet(bool ifRFE,boost::mt19937& generator,double Fitness,double* original_Data,double* axis_data, int no_gene, Cluster_Node* cur_Node)
{
	/*
	if (Fitness <= cur_Node->average)
		return;*/
	
	if (Fitness == cur_Node->Optimal_Fitness&&isSameIn(original_Data,cur_Node->original_Data,no_gene))
		return;
		
	if (cur_Node->size_of_train_set < cur_Node->max_size_of_train_set)
	{//train_set not full
		if (ifRFE)
		{
			cur_Node->train_set[cur_Node->size_of_train_set].ifRFE = true;
			cur_Node->train_set[cur_Node->size_of_train_set].fitness = Fitness;
		}
		else
		{
			cur_Node->train_set[cur_Node->size_of_train_set].ifRFE = false;
			cur_Node->train_set[cur_Node->size_of_train_set].rb_fitness = Fitness;
		}
		for (int i = 0; i < no_gene; i++)
		{
			cur_Node->train_set[cur_Node->size_of_train_set].axis_data[i] = axis_data[i];
			cur_Node->train_set[cur_Node->size_of_train_set].original_Data[i] = original_Data[i];
		}
		
		cur_Node->average = cur_Node->average * cur_Node->size_of_train_set + Fitness;
		cur_Node->size_of_train_set++;
		cur_Node->average /= cur_Node->size_of_train_set;
	}
	else
	{
		int r,count = 0;
		boost::uniform_real<> uniform_real_generate_u(0.0, 1.0);
		boost::variate_generator< boost::mt19937&, boost::uniform_real<> > random_real_num_u(generator, uniform_real_generate_u);
		/*
		do { 
			count++;
			if (count > cur_Node->size_of_train_set * 2)return;
			r = (int)(random_real_num_u() * cur_Node->size_of_train_set);
		}while(cur_Node->train_set[r].fitness> Fitness);*/
		r = (int)(random_real_num_u() * cur_Node->size_of_train_set);
		cur_Node->average -= (cur_Node->train_set[r].fitness / cur_Node->size_of_train_set);

		if (ifRFE)
		{
			cur_Node->train_set[r].ifRFE = true;
			cur_Node->train_set[r].fitness = Fitness;
		}
		else
		{
			cur_Node->train_set[r].ifRFE = false;
			cur_Node->train_set[r].rb_fitness = Fitness;
		}
		for (int i = 0; i < no_gene; i++)
		{
			cur_Node->train_set[r].axis_data[i] = axis_data[i];
			cur_Node->train_set[r].original_Data[i] = original_Data[i];
		}

		cur_Node->average += (Fitness / cur_Node->size_of_train_set);
		
	}
	
}
// 随机+避免重复
void UpdateTrainSet_V2(bool ifRFE, boost::mt19937& generator, double Fitness, double* original_Data, double* axis_data, int no_gene, Cluster_Node* cur_Node)
{
	if (Fitness == cur_Node->Optimal_Fitness && isSameIn(original_Data, cur_Node->original_Data, no_gene))
		return;
	if (cur_Node->size_of_train_set < cur_Node->max_size_of_train_set)
	{//train_set not full
		if (cur_Node->size_of_train_set != 0)
		{
			vector<NewType> disVec; NewType nType;
			for (int test = 0; test < cur_Node->size_of_train_set; test++)
			{
				nType.data = Distance(original_Data, cur_Node->train_set[test].original_Data, no_gene);
				nType.id = test;
				disVec.push_back(nType);
			}
			sort(disVec.begin(), disVec.end(), Compare_NewType_Asc);//升序排列
			if (disVec[0].data == 0)
				return;
		}
		cur_Node->train_set[cur_Node->size_of_train_set].ifRFE = true;
		cur_Node->train_set[cur_Node->size_of_train_set].fitness = Fitness;
		for (int i = 0; i < no_gene; i++)
		{
			cur_Node->train_set[cur_Node->size_of_train_set].axis_data[i] = axis_data[i];
			cur_Node->train_set[cur_Node->size_of_train_set].original_Data[i] = original_Data[i];
		}
		cur_Node->average = cur_Node->average * cur_Node->size_of_train_set + Fitness;
		cur_Node->size_of_train_set++;
		cur_Node->average /= cur_Node->size_of_train_set;
	}
	else
	{
		bool flag = false;
		vector<NewType> disVec; NewType nType;
		for (int test = 0; test < cur_Node->size_of_train_set; test++)
		{
			nType.data = Distance(original_Data, cur_Node->train_set[test].original_Data, no_gene);
			nType.id = test;
			disVec.push_back(nType);
		}
		sort(disVec.begin(), disVec.end(), Compare_NewType_Asc);//升序排列
		if (disVec[0].data == 0)
			flag = true;
		if (!flag)
		{
			int r, count = 0;
			//if(cur_Node->average)
			boost::uniform_real<> uniform_real_generate_u(0.0, 1.0);
			boost::variate_generator< boost::mt19937&, boost::uniform_real<> > random_real_num_u(generator, uniform_real_generate_u);

			r = (int)(random_real_num_u() * cur_Node->size_of_train_set);
			cur_Node->average -= (cur_Node->train_set[r].fitness / cur_Node->size_of_train_set);

			cur_Node->train_set[r].ifRFE = true;
			cur_Node->train_set[r].fitness = Fitness;
			for (int i = 0; i < no_gene; i++)
			{
				cur_Node->train_set[r].axis_data[i] = axis_data[i];
				cur_Node->train_set[r].original_Data[i] = original_Data[i];
			}

			cur_Node->average += (Fitness / cur_Node->size_of_train_set);
		}
	}

}

int RecordRevisiting_V2(
	bool& ifRFE,
	boost::mt19937& generator, double* original_Data,
	double* cur_Chromosome, double cur_Chromonsome_Fitness,
	int no_gene, NonRevisitingScheme* cur_NRS, int* Current_ID, double** cur_Interval, vector<Selection_Strategy>& Select_Vector)
{

	double node_difference;
	Cluster_Node* cur_Node;
	int visitTimes = 0;
	RecordRevisiting_NodeSearch(cur_Chromosome, no_gene, &(*cur_NRS).Solution_Tree, &cur_Node);//寻找需要被操作的目标节点
	//计算cur_Chormosome与目标节点中最佳位置的区别，其中no_gene是目标函数维度数
	node_difference = Cluster_Node_Difference(cur_Node, cur_Chromosome, no_gene);
	if (node_difference == 0)//所属子区间已经被访问，根据当前节点信息更新目标节点
	{// the current node exist
		Increas_No_Visit(cur_Node);
		visitTimes = (*cur_Node).no_Visit;

		// update, and store the best fitness value    
		if (cur_Chromonsome_Fitness > (*cur_Node).Optimal_Fitness)
		{
			for (int i = 0; i < no_gene; ++i)
			{
				(*cur_Node).Optimal_Data[i] = cur_Chromosome[i];
				(*cur_Node).original_Data[i] = original_Data[i];
			}
			(*cur_Node).Optimal_Fitness = cur_Chromonsome_Fitness;
		}
		else
		{
			UpdateTrainSet(ifRFE, generator, cur_Chromonsome_Fitness, original_Data, cur_Chromosome, no_gene, cur_Node);
		}
	}
	else//所属子区间未被访问，insert data
	{
		Cluster_Node* leaf_Node = cur_Node;
		double* cur_Data = cur_Chromosome;
		int i, v;
		int cur_Dimension = no_gene;//个体维度
		double cur_Fitness = cur_Chromonsome_Fitness;
		double interval_diff;

		//cur_Node is the parent node that need to insert 
		(*cur_NRS).Solution_Tree.no_Leaf++;//这个参数只记录有实际意义能代表个体的的节点数，复制过来的重复代表的不计入
		if (cur_Node == NULL)
			printf("NULL\n");
		// current node is root, then insert and replace it
		if ((*leaf_Node).no_Visit == 0 && (*leaf_Node).Parent == NULL)
		{//============ Root Node
			++(*leaf_Node).no_Visit;
			for (i = 0; i < cur_Dimension; ++i)
			{
				(*leaf_Node).Optimal_Data[i] = cur_Data[i];
				(*leaf_Node).original_Data[i] = original_Data[i];
			}
			(*leaf_Node).Optimal_Fitness = cur_Fitness;

			(*leaf_Node).ID_Parent = -1;
			(*leaf_Node).ID_Self = (*Current_ID);
			++(*Current_ID);
		}
		else
		{	//============ Not Root
			for (i = 0; i < cur_Dimension; ++i)
				if ((*leaf_Node).Optimal_Data[i] != cur_Data[i] &&
					((*leaf_Node).Dimension == -1 || interval_diff < fabs((*leaf_Node).Optimal_Data[i] - cur_Data[i])))
					//找差距最大的维度
				{
					(*leaf_Node).Dimension = i;
					(*leaf_Node).pseudo_Dimension = i;
					//Assume it is used in integer, Threshold = the critical line
					//选了个中间值做threshold，为了将所属子空间分为两份？
					(*leaf_Node).Threshold = ceil(0.5 * ((*leaf_Node).Optimal_Data[i] + cur_Data[i])) - 0.5;
					interval_diff = fabs((*leaf_Node).Optimal_Data[i] - cur_Data[i]);
				}

			(*leaf_Node).Child_Left = (Cluster_Node*)malloc(sizeof(Cluster_Node));
			(*leaf_Node).Child_Right = (Cluster_Node*)malloc(sizeof(Cluster_Node));

			Cluster_Node_Contruction(leaf_Node, (*leaf_Node).Child_Right, cur_Dimension);
			Cluster_Node_Contruction(leaf_Node, (*leaf_Node).Child_Left, cur_Dimension);

			if ((*leaf_Node).Optimal_Data[(*leaf_Node).Dimension] < cur_Data[(*leaf_Node).Dimension])
			{
				for (i = 0; i < cur_Dimension; ++i)
				{
					(*(*leaf_Node).Child_Left).Optimal_Data[i] = (*leaf_Node).Optimal_Data[i];
					(*(*leaf_Node).Child_Left).original_Data[i] = (*leaf_Node).original_Data[i];
					(*(*leaf_Node).Child_Right).Optimal_Data[i] = cur_Data[i];
					(*(*leaf_Node).Child_Right).original_Data[i] = original_Data[i];
				}

				(*(*leaf_Node).Child_Left).Optimal_Fitness = (*leaf_Node).Optimal_Fitness;
				(*(*leaf_Node).Child_Right).Optimal_Fitness = cur_Fitness;

				(*(*leaf_Node).Child_Left).ID_Parent = (*(*leaf_Node).Child_Right).ID_Parent = (*leaf_Node).ID_Self;

				(*(*leaf_Node).Child_Left).ID_Self = (*Current_ID);
				(*(*leaf_Node).Child_Right).ID_Self = (*Current_ID) + 1;
				(*Current_ID) += 2;

				//rb train set
				for (i = 0; i < (*leaf_Node).size_of_train_set; i++)
				{
					(*(*leaf_Node).Child_Left).train_set[i].fitness = (*leaf_Node).train_set[i].fitness;;
					(*(*leaf_Node).Child_Left).train_set[i].rb_fitness = (*leaf_Node).train_set[i].rb_fitness;
					for (v = 0; v < cur_Dimension; v++)
					{
						(*(*leaf_Node).Child_Left).train_set[i].axis_data[v] = (*leaf_Node).train_set[i].axis_data[v];
						(*(*leaf_Node).Child_Left).train_set[i].original_Data[v] = (*leaf_Node).train_set[i].original_Data[v];
					}
					(*(*leaf_Node).Child_Left).train_set[i].ifRFE = (*leaf_Node).train_set[i].ifRFE;

					(*(*leaf_Node).Child_Left).size_of_train_set = (*leaf_Node).size_of_train_set;
				}

			}
			else
			{
				for (i = 0; i < cur_Dimension; ++i)
				{
					(*(*leaf_Node).Child_Left).Optimal_Data[i] = cur_Data[i];
					(*(*leaf_Node).Child_Right).Optimal_Data[i] = (*leaf_Node).Optimal_Data[i];
					(*(*leaf_Node).Child_Right).original_Data[i] = (*leaf_Node).original_Data[i];
					(*(*leaf_Node).Child_Left).original_Data[i] = original_Data[i];
				}


				(*(*leaf_Node).Child_Left).Optimal_Fitness = cur_Fitness;
				(*(*leaf_Node).Child_Right).Optimal_Fitness = (*leaf_Node).Optimal_Fitness;

				(*(*leaf_Node).Child_Left).ID_Parent = (*(*leaf_Node).Child_Right).ID_Parent = (*leaf_Node).ID_Self;

				(*(*leaf_Node).Child_Left).ID_Self = (*Current_ID);
				(*(*leaf_Node).Child_Right).ID_Self = (*Current_ID) + 1;
				(*Current_ID) += 2;

				for (i = 0; i < (*leaf_Node).size_of_train_set; i++)
				{
					(*(*leaf_Node).Child_Right).train_set[i].fitness = (*leaf_Node).train_set[i].fitness;;
					(*(*leaf_Node).Child_Right).train_set[i].rb_fitness = (*leaf_Node).train_set[i].rb_fitness;
					for (v = 0; v < cur_Dimension; v++)
					{
						(*(*leaf_Node).Child_Right).train_set[i].axis_data[v] = (*leaf_Node).train_set[i].axis_data[v];
						(*(*leaf_Node).Child_Right).train_set[i].original_Data[v] = (*leaf_Node).train_set[i].original_Data[v];
					}
					(*(*leaf_Node).Child_Right).train_set[i].ifRFE = (*leaf_Node).train_set[i].ifRFE;

					(*(*leaf_Node).Child_Right).size_of_train_set = (*leaf_Node).size_of_train_set;
				}
			}
			//先判断左右子节点是否饱和，并将Dimension设为-1或-2，并将饱和的节点都设为-2
			NonRevisitingScheme_UnConstraint_TreePath(leaf_Node, (*cur_NRS).Solution_Tree.cur_Interval, &(*cur_NRS).Solution_Tree.no_Leaf, (*cur_NRS).Solution_Tree.no_Dimension);
			visitTimes = 1;
			Archive_Leaf(leaf_Node, Select_Vector);
		}//	if((*leaf_Node).no_Visit == 0 && (*leaf_Node).Parent == NULL)
		if ((*cur_NRS).Max_no_Leaf < (*cur_NRS).Solution_Tree.no_Leaf)
			(*cur_NRS).Max_no_Leaf = (*cur_NRS).Solution_Tree.no_Leaf;
	}//	if(node_difference == 0)
//	return node_difference;
	return visitTimes;
}

void DeliverOptimal(Cluster_Node* cur_Node, int no_gene)
{
	Cluster_Node* help = cur_Node;
	while(help->Parent != NULL)
	{
		if (help->Optimal_Fitness > help->Parent->Optimal_Fitness)
		{
			//help->deliver = true;
			if (help == help->Parent->Child_Left)
				help->Parent->fromwhere = 1;
			if (help == help->Parent->Child_Right)
				help->Parent->fromwhere = 2;

			for (int i = 0; i < no_gene; ++i)
			{
				help->Parent->Optimal_Data[i] = help->Optimal_Data[i];
				help->Parent->original_Data[i] = help->original_Data[i];
			}
			help->Parent->Optimal_Fitness = help->Optimal_Fitness;

			help = help->Parent;
		}
		else break;
	}

}

int RecordRevisiting_V4(
	bool &ifRFE,
	boost::mt19937& generator, double* original_Data,
	double* cur_Chromosome, double cur_Chromonsome_Fitness,
	int no_gene, NonRevisitingScheme* cur_NRS, int* Current_ID, double** cur_Interval, vector<Selection_Strategy>& Select_Vector)
{
	
	double node_difference;
	Cluster_Node* cur_Node;
	int visitTimes = 0;
	RecordRevisiting_NodeSearch(cur_Chromosome, no_gene, &(*cur_NRS).Solution_Tree, &cur_Node);//寻找需要被操作的目标节点
	//计算cur_Chormosome与目标节点中最佳位置的区别，其中no_gene是目标函数维度数
	node_difference = Cluster_Node_Difference(cur_Node, cur_Chromosome, no_gene);
	if (node_difference == 0)//所属子区间已经被访问，根据当前节点信息更新目标节点
	{// the current node exist
		Increas_No_Visit(cur_Node);
		visitTimes = (*cur_Node).no_Visit;

		// update, and store the best fitness value    
		if (cur_Chromonsome_Fitness > (*cur_Node).Optimal_Fitness)
		{
			for (int i = 0; i < no_gene; ++i)
			{
				(*cur_Node).Optimal_Data[i] = cur_Chromosome[i];
				(*cur_Node).original_Data[i] = original_Data[i];
			}
			(*cur_Node).Optimal_Fitness = cur_Chromonsome_Fitness;

			DeliverOptimal(cur_Node, no_gene);

		}
		else
		{
			UpdateTrainSet_V2(ifRFE,generator, cur_Chromonsome_Fitness, original_Data, cur_Chromosome, no_gene, cur_Node);
		}
	}
	else//所属子区间未被访问，insert data
	{
		Cluster_Node* leaf_Node = cur_Node;
		double* cur_Data = cur_Chromosome;
		int i,v;
		int cur_Dimension = no_gene;//个体维度
		double cur_Fitness = cur_Chromonsome_Fitness;
		double interval_diff;

		//cur_Node is the parent node that need to insert 
		(*cur_NRS).Solution_Tree.no_Leaf++;//这个参数只记录有实际意义能代表个体的的节点数，复制过来的重复代表的不计入
		if (cur_Node == NULL)
			printf("NULL\n");
		// current node is root, then insert and replace it
		if ((*leaf_Node).no_Visit == 0 && (*leaf_Node).Parent == NULL)
		{//============ Root Node
			++(*leaf_Node).no_Visit;
			for (i = 0; i < cur_Dimension; ++i)
			{
				(*leaf_Node).Optimal_Data[i] = cur_Data[i];
				(*leaf_Node).original_Data[i] = original_Data[i];
			}
			(*leaf_Node).Optimal_Fitness = cur_Fitness;

			(*leaf_Node).ID_Parent = -1;
			(*leaf_Node).ID_Self = (*Current_ID);
			++(*Current_ID);
		}
		else
		{	//============ Not Root
			for (i = 0; i < cur_Dimension; ++i)
				if ((*leaf_Node).Optimal_Data[i] != cur_Data[i] &&
					((*leaf_Node).Dimension == -1 || interval_diff < fabs((*leaf_Node).Optimal_Data[i] - cur_Data[i])))
					//找差距最大的维度
				{
					(*leaf_Node).Dimension = i;
					(*leaf_Node).pseudo_Dimension = i;
					//Assume it is used in integer, Threshold = the critical line
					//选了个中间值做threshold，为了将所属子空间分为两份？
					(*leaf_Node).Threshold = ceil(0.5 * ((*leaf_Node).Optimal_Data[i] + cur_Data[i])) - 0.5;
					interval_diff = fabs((*leaf_Node).Optimal_Data[i] - cur_Data[i]);
				}

			(*leaf_Node).Child_Left = (Cluster_Node*)malloc(sizeof(Cluster_Node));
			(*leaf_Node).Child_Right = (Cluster_Node*)malloc(sizeof(Cluster_Node));

			Cluster_Node_Contruction(leaf_Node, (*leaf_Node).Child_Right, cur_Dimension);
			Cluster_Node_Contruction(leaf_Node, (*leaf_Node).Child_Left, cur_Dimension);

			if ((*leaf_Node).Optimal_Data[(*leaf_Node).Dimension] < cur_Data[(*leaf_Node).Dimension])
			{
				for (i = 0; i < cur_Dimension; ++i)
				{
					(*(*leaf_Node).Child_Left).Optimal_Data[i] = (*leaf_Node).Optimal_Data[i];
					(*(*leaf_Node).Child_Left).original_Data[i] = (*leaf_Node).original_Data[i];
					(*(*leaf_Node).Child_Right).Optimal_Data[i] = cur_Data[i];
					(*(*leaf_Node).Child_Right).original_Data[i] = original_Data[i];
				}

				(*(*leaf_Node).Child_Left).Optimal_Fitness = (*leaf_Node).Optimal_Fitness;
				(*(*leaf_Node).Child_Right).Optimal_Fitness = cur_Fitness;

				(*(*leaf_Node).Child_Left).ID_Parent = (*(*leaf_Node).Child_Right).ID_Parent = (*leaf_Node).ID_Self;

				(*(*leaf_Node).Child_Left).ID_Self = (*Current_ID);
				(*(*leaf_Node).Child_Right).ID_Self = (*Current_ID) + 1;
				(*Current_ID) += 2;

				//rb train set
				(*(*leaf_Node).Child_Left).average = (*leaf_Node).average;
				for (i = 0; i < (*leaf_Node).size_of_train_set; i++)
				{
					(*(*leaf_Node).Child_Left).train_set[i].fitness = (*leaf_Node).train_set[i].fitness;;
					(*(*leaf_Node).Child_Left).train_set[i].rb_fitness = (*leaf_Node).train_set[i].rb_fitness;
					for (v = 0; v < cur_Dimension; v++)
					{
						(*(*leaf_Node).Child_Left).train_set[i].axis_data[v] = (*leaf_Node).train_set[i].axis_data[v];
						(*(*leaf_Node).Child_Left).train_set[i].original_Data[v] = (*leaf_Node).train_set[i].original_Data[v];
					}
					(*(*leaf_Node).Child_Left).train_set[i].ifRFE = (*leaf_Node).train_set[i].ifRFE;
					
					(*(*leaf_Node).Child_Left).size_of_train_set = (*leaf_Node).size_of_train_set;
				}

				DeliverOptimal((*leaf_Node).Child_Right, no_gene);//左孩子继承了父节点，右孩子deliver
				(*(*leaf_Node).Child_Left).copy = true;
			}
			else
			{
				for (i = 0; i < cur_Dimension; ++i)
				{
					(*(*leaf_Node).Child_Left).Optimal_Data[i] = cur_Data[i];
					(*(*leaf_Node).Child_Right).Optimal_Data[i] = (*leaf_Node).Optimal_Data[i];
					(*(*leaf_Node).Child_Right).original_Data[i] = (*leaf_Node).original_Data[i];
					(*(*leaf_Node).Child_Left).original_Data[i] = original_Data[i];
				}
				

				(*(*leaf_Node).Child_Left).Optimal_Fitness = cur_Fitness;
				(*(*leaf_Node).Child_Right).Optimal_Fitness = (*leaf_Node).Optimal_Fitness;

				(*(*leaf_Node).Child_Left).ID_Parent = (*(*leaf_Node).Child_Right).ID_Parent = (*leaf_Node).ID_Self;

				(*(*leaf_Node).Child_Left).ID_Self = (*Current_ID);
				(*(*leaf_Node).Child_Right).ID_Self = (*Current_ID) + 1;
				(*Current_ID) += 2;

				(*(*leaf_Node).Child_Right).average = (*leaf_Node).average;
				for (i = 0; i < (*leaf_Node).size_of_train_set; i++)
				{
					(*(*leaf_Node).Child_Right).train_set[i].fitness = (*leaf_Node).train_set[i].fitness;;
					(*(*leaf_Node).Child_Right).train_set[i].rb_fitness = (*leaf_Node).train_set[i].rb_fitness;
					for (v = 0; v < cur_Dimension; v++)
					{
						(*(*leaf_Node).Child_Right).train_set[i].axis_data[v] = (*leaf_Node).train_set[i].axis_data[v];
						(*(*leaf_Node).Child_Right).train_set[i].original_Data[v] = (*leaf_Node).train_set[i].original_Data[v];
					}
					(*(*leaf_Node).Child_Right).train_set[i].ifRFE = (*leaf_Node).train_set[i].ifRFE;

					(*(*leaf_Node).Child_Right).size_of_train_set = (*leaf_Node).size_of_train_set;
				}

				DeliverOptimal((*leaf_Node).Child_Left, no_gene);
				(*(*leaf_Node).Child_Right).copy = true;

			}
			//先判断左右子节点是否饱和，并将Dimension设为-1或-2，并将饱和的节点都设为-2
			NonRevisitingScheme_UnConstraint_TreePath(leaf_Node, (*cur_NRS).Solution_Tree.cur_Interval, &(*cur_NRS).Solution_Tree.no_Leaf, (*cur_NRS).Solution_Tree.no_Dimension);
			visitTimes = 1;
			Archive_Leaf(leaf_Node, Select_Vector);
		}//	if((*leaf_Node).no_Visit == 0 && (*leaf_Node).Parent == NULL)
		if ((*cur_NRS).Max_no_Leaf < (*cur_NRS).Solution_Tree.no_Leaf)
			(*cur_NRS).Max_no_Leaf = (*cur_NRS).Solution_Tree.no_Leaf;
	}//	if(node_difference == 0)
//	return node_difference;
	return visitTimes;
}

RBFNetwork* FindRbModel(Cluster_Node* cur_node, Cluster_Node* root)
{
	RBFNetwork* rb;
	Cluster_Node* help = cur_node;
	if (cur_node->rbTrained)
	{
		while (!help->rbIsHere)
		{
			if (help->Parent == NULL)//root
				return help->rb;
			help = help->Parent;
			
		}
		rb = help->rb;
	}
	else rb = root->rb;

	//cout << "------the node id is:  " << cur_node->ID_Self << endl;
	return rb;
}

RBFNetwork* FindRbModel_V2(Cluster_Node* cur_node, Cluster_Node* root)
{
	RBFNetwork* rb;
	Cluster_Node* help = cur_node;
	//if (cur_node->rbTrained)
	//{
	while (!help->rbIsHere)
	{
		if (help->Parent == NULL)//root
			return help->rb;
		help = help->Parent;

	}
	rb = help->rb;
	//}
	//else rb = root->rb;

	return rb;
}

double RecordRevisiting_V3(
	int& Fes, CEC2013* pFunc,
	bool &ifRFE,
	boost::mt19937& generator, double* original_Data,
	double* cur_Chromosome,
	int no_gene, NonRevisitingScheme* cur_NRS, int* Current_ID, double** cur_Interval, vector<Selection_Strategy>& Select_Vector)
{//删除了 double cur_Chromonsome_Fitness 参数
	double RFitness;
	double node_difference;
	Cluster_Node* cur_Node;
	int visitTimes = 0;
	RecordRevisiting_NodeSearch(cur_Chromosome, no_gene, &(*cur_NRS).Solution_Tree, &cur_Node);
	node_difference = Cluster_Node_Difference(cur_Node, cur_Chromosome, no_gene);
	if (node_difference == 0)
	{// the current node exist
		Increas_No_Visit(cur_Node);
		visitTimes = (*cur_Node).no_Visit;
		int v;
		RBFNetwork* rb;
		rb = FindRbModel(cur_Node, (*cur_NRS).Solution_Tree.Root);
		struct individual_fitness t;
		t.in.assign(no_gene, 0);
		for (v = 0; v < no_gene; v++)
		{
			t.in[v] = original_Data[v];
		}
		double rbFitness1 = rb->predictValue(t.in);
		for (v = 0; v < no_gene; v++)
		{
			t.in[v] = rb->bestData[v];
		}
		double rbFitness2 = rb->predictValue(t.in);
		if (rb == (*cur_NRS).Solution_Tree.Root->rb)
			rbFitness2 = 0.8 * rbFitness2;
		if (rbFitness1 > rbFitness2)
		{
			ifRFE = true;
			double  cur_Chromonsome_Fitness = Fitness(original_Data, Fes, pFunc);
			RFitness = cur_Chromonsome_Fitness;
			if (cur_Chromonsome_Fitness > (*cur_Node).Optimal_Fitness)
			{
				UpdateTrainSet(true, generator, cur_Node->Optimal_Fitness, cur_Node->original_Data, cur_Node->Optimal_Data, no_gene, cur_Node);
				for (int i = 0; i < no_gene; ++i)
				{
					(*cur_Node).Optimal_Data[i] = cur_Chromosome[i];
					(*cur_Node).original_Data[i] = original_Data[i];
				}
				(*cur_Node).Optimal_Fitness = cur_Chromonsome_Fitness;
			}
		}
		else
		{
			UpdateTrainSet(ifRFE, generator, rbFitness1, original_Data, cur_Chromosome, no_gene, cur_Node);
		}
	}
	else//所属子区间未被访问，insert data
	{
		Cluster_Node* leaf_Node = cur_Node;
		double* cur_Data = cur_Chromosome;
		int i,v;
		int cur_Dimension = no_gene;//个体维度
		ifRFE = true;
		double cur_Fitness = Fitness(original_Data, Fes, pFunc);
		RFitness = cur_Fitness;
		//double cur_Fitness = cur_Chromonsome_Fitness;
		double interval_diff;

		(*cur_NRS).Solution_Tree.no_Leaf++;//这个参数只记录有实际意义能代表个体的的节点数，复制过来的重复代表的不计入
		if (cur_Node == NULL)
			printf("NULL\n");
		
		
		for (i = 0; i < cur_Dimension; ++i)
			if ((*leaf_Node).Optimal_Data[i] != cur_Data[i] &&
				((*leaf_Node).Dimension == -1 || interval_diff < fabs((*leaf_Node).Optimal_Data[i] - cur_Data[i])))
					//找差距最大的维度
			{
				(*leaf_Node).Dimension = i;
				(*leaf_Node).pseudo_Dimension = i;
				//Assume it is used in integer, Threshold = the critical line
				//选了个中间值做threshold，为了将所属子空间分为两份？
				(*leaf_Node).Threshold = ceil(0.5 * ((*leaf_Node).Optimal_Data[i] + cur_Data[i])) - 0.5;
				interval_diff = fabs((*leaf_Node).Optimal_Data[i] - cur_Data[i]);
			}

		(*leaf_Node).Child_Left = (Cluster_Node*)malloc(sizeof(Cluster_Node));
		(*leaf_Node).Child_Right = (Cluster_Node*)malloc(sizeof(Cluster_Node));

		Cluster_Node_Contruction(leaf_Node, (*leaf_Node).Child_Right, cur_Dimension);
		Cluster_Node_Contruction(leaf_Node, (*leaf_Node).Child_Left, cur_Dimension);

		if ((*leaf_Node).Optimal_Data[(*leaf_Node).Dimension] < cur_Data[(*leaf_Node).Dimension])
		{
			for (i = 0; i < cur_Dimension; ++i)
			{
				(*(*leaf_Node).Child_Left).Optimal_Data[i] = (*leaf_Node).Optimal_Data[i];
				(*(*leaf_Node).Child_Right).Optimal_Data[i] = cur_Data[i];
				(*(*leaf_Node).Child_Left).original_Data[i] = (*leaf_Node).original_Data[i];
				(*(*leaf_Node).Child_Right).original_Data[i] = original_Data[i];
			}
				
			(*(*leaf_Node).Child_Left).Optimal_Fitness = (*leaf_Node).Optimal_Fitness;
			(*(*leaf_Node).Child_Right).Optimal_Fitness = cur_Fitness;

			(*(*leaf_Node).Child_Left).ID_Parent = (*(*leaf_Node).Child_Right).ID_Parent = (*leaf_Node).ID_Self;

			(*(*leaf_Node).Child_Left).ID_Self = (*Current_ID);
			(*(*leaf_Node).Child_Right).ID_Self = (*Current_ID) + 1;
			(*Current_ID) += 2;

			//rb train set
			for (i = 0; i < (*leaf_Node).size_of_train_set; i++)
			{
				(*(*leaf_Node).Child_Left).train_set[i].fitness = (*leaf_Node).train_set[i].fitness;;
				(*(*leaf_Node).Child_Left).train_set[i].rb_fitness = (*leaf_Node).train_set[i].rb_fitness;
				for (v = 0; v < cur_Dimension; v++)
				{
					(*(*leaf_Node).Child_Left).train_set[i].axis_data[v] = (*leaf_Node).train_set[i].axis_data[v];
					(*(*leaf_Node).Child_Left).train_set[i].original_Data[v] = (*leaf_Node).train_set[i].original_Data[v];
				}				
				(*(*leaf_Node).Child_Left).train_set[i].ifRFE = (*leaf_Node).train_set[i].ifRFE;

				(*(*leaf_Node).Child_Left).size_of_train_set = (*leaf_Node).size_of_train_set;
			}

		}
		else
		{
			for (i = 0; i < cur_Dimension; ++i)
			{
				(*(*leaf_Node).Child_Left).Optimal_Data[i] = cur_Data[i];
				(*(*leaf_Node).Child_Right).Optimal_Data[i] = (*leaf_Node).Optimal_Data[i];
				(*(*leaf_Node).Child_Right).original_Data[i] = (*leaf_Node).original_Data[i];
				(*(*leaf_Node).Child_Left).original_Data[i] = original_Data[i];
			}

			(*(*leaf_Node).Child_Left).Optimal_Fitness = cur_Fitness;
			(*(*leaf_Node).Child_Right).Optimal_Fitness = (*leaf_Node).Optimal_Fitness;

			(*(*leaf_Node).Child_Left).ID_Parent = (*(*leaf_Node).Child_Right).ID_Parent = (*leaf_Node).ID_Self;

			(*(*leaf_Node).Child_Left).ID_Self = (*Current_ID);
			(*(*leaf_Node).Child_Right).ID_Self = (*Current_ID) + 1;
			(*Current_ID) += 2;

			for (i = 0; i < (*leaf_Node).size_of_train_set; i++)
			{
				(*(*leaf_Node).Child_Right).train_set[i].fitness = (*leaf_Node).train_set[i].fitness;;
				(*(*leaf_Node).Child_Right).train_set[i].rb_fitness = (*leaf_Node).train_set[i].rb_fitness;
				for(v = 0; v < cur_Dimension; v++)
				{
					(*(*leaf_Node).Child_Right).train_set[i].axis_data[v] = (*leaf_Node).train_set[i].axis_data[v];
					(*(*leaf_Node).Child_Right).train_set[i].original_Data[v] = (*leaf_Node).train_set[i].original_Data[v];
				}
				(*(*leaf_Node).Child_Right).train_set[i].ifRFE = (*leaf_Node).train_set[i].ifRFE;

				(*(*leaf_Node).Child_Right).size_of_train_set = (*leaf_Node).size_of_train_set;
			}
		}
			//先判断左右子节点是否饱和，并将Dimension设为-1或-2，并将饱和的节点都设为-2
		NonRevisitingScheme_UnConstraint_TreePath(leaf_Node, (*cur_NRS).Solution_Tree.cur_Interval, &(*cur_NRS).Solution_Tree.no_Leaf, (*cur_NRS).Solution_Tree.no_Dimension);
		visitTimes = 1;
		Archive_Leaf(leaf_Node, Select_Vector);
		
		if ((*cur_NRS).Max_no_Leaf < (*cur_NRS).Solution_Tree.no_Leaf)
			(*cur_NRS).Max_no_Leaf = (*cur_NRS).Solution_Tree.no_Leaf;
	}//	if(node_difference == 0)

	if (ifRFE) 
		return RFitness;
	else 
		return -1.0;
}

RBFNetwork* FindRB(double* original_Data, double* cur_Chromosome,
	int no_gene, NonRevisitingScheme* cur_NRS)
{
	Cluster_Node* cur_Node;
	RecordRevisiting_NodeSearch(cur_Chromosome, no_gene, &(*cur_NRS).Solution_Tree, &cur_Node);		
	RBFNetwork* rb;
	//rb = FindRbModel_V2(cur_Node, (*cur_NRS).Solution_Tree.Root);
	rb = FindRbModel(cur_Node, (*cur_NRS).Solution_Tree.Root);
	/*
		struct individual_fitness t;
		t.in.assign(no_gene, 0);
		for (v = 0; v < no_gene; v++)
		{
			t.in[v] = original_Data[v];
		}
		double rbFitness1 = rb->predictValue(t.in);
		for (v = 0; v < no_gene; v++)
		{
			t.in[v] = rb->bestData[v];
		}
		double rbFitness2 = rb->predictValue(t.in);*/	
	return rb;
}
RBFNetwork* FindRB2(double* cur_Chromosome,
	int no_gene, NonRevisitingScheme* cur_NRS)
{
	Cluster_Node* cur_Node;
	RecordRevisiting_NodeSearch(cur_Chromosome, no_gene, &(*cur_NRS).Solution_Tree, &cur_Node);
	RBFNetwork* rb;
	//rb = FindRbModel(cur_Node, (*cur_NRS).Solution_Tree.Root);
	rb = cur_Node->rb;
	if (rb == NULL)
		cout << "error" << endl;
	return rb;
}


RBFNetwork* FindRB_V2(double* original_Data, double* cur_Chromosome,
	int no_gene, NonRevisitingScheme* cur_NRS)
{
	RBFNetwork* rb;
	Cluster_Node* cur_Node;
	double min_bound, max_bound;
	Cluster_Tree_SearchInterval_Set(&(*cur_NRS).Solution_Tree);
	// 从根节点开始查找
	cur_Node = NULL;
	cur_Node = (*cur_NRS).Solution_Tree.Root;
	while (cur_Node->pseudo_Dimension != -1)
	{
		min_bound = (*cur_NRS).Solution_Tree.cur_Interval[cur_Node->pseudo_Dimension][0];
		max_bound = (*cur_NRS).Solution_Tree.cur_Interval[cur_Node->pseudo_Dimension][1];
		if (cur_Node->rbIsHere&&cur_Node->Parent!=NULL)
		{
			return cur_Node->rb;
		}
			
		//		if((*cur_Chromosome)[(*(*cur_Node)).Dimension] < (*(*cur_Node)).Threshold)
		if (cur_Chromosome[cur_Node->pseudo_Dimension] < cur_Node->Threshold)
		{//visit the left node
			(*cur_NRS).Solution_Tree.cur_Interval[cur_Node->pseudo_Dimension][1] = cur_Node->Threshold;
			cur_Node = cur_Node->Child_Left;
		}
		else
		{// visit the right node
			(*cur_NRS).Solution_Tree.cur_Interval[cur_Node->pseudo_Dimension][0] = cur_Node->Threshold;
			cur_Node = cur_Node->Child_Right;
		}
	}
	return (*cur_NRS).Solution_Tree.Root->rb;

	//RecordRevisiting_NodeSearch(cur_Chromosome, no_gene, &(*cur_NRS).Solution_Tree, &cur_Node);
	//rb = FindRbModel(cur_Node, (*cur_NRS).Solution_Tree.Root);
	return rb;
}


void Record_Cluster_Node_Write(Cluster_Node *cur_Node, double ***cur_Interval, int no_dimension, FILE *tree_ptr)
{
	int i;
	double min_bound, max_bound;
	if((*cur_Node).Child_Left != NULL || (*cur_Node).Child_Right != NULL)
	{
		min_bound = (*cur_Interval)[(*cur_Node).pseudo_Dimension][0];
		max_bound = (*cur_Interval)[(*cur_Node).pseudo_Dimension][1];

		if((*cur_Node).Child_Left != NULL)
		{
			(*cur_Interval)[(*cur_Node).pseudo_Dimension][0] = min_bound;
			(*cur_Interval)[(*cur_Node).pseudo_Dimension][1] = (*cur_Node).Threshold;
			Cluster_Node_Write((*cur_Node).Child_Left, cur_Interval, no_dimension, tree_ptr);
		}
		if((*cur_Node).Child_Right != NULL)
		{
			(*cur_Interval)[(*cur_Node).pseudo_Dimension][0] = (*cur_Node).Threshold;
			(*cur_Interval)[(*cur_Node).pseudo_Dimension][1] = max_bound;
			Cluster_Node_Write((*cur_Node).Child_Right, cur_Interval, no_dimension, tree_ptr);
		}
		(*cur_Interval)[(*cur_Node).pseudo_Dimension][0] = min_bound;
		(*cur_Interval)[(*cur_Node).pseudo_Dimension][1] = max_bound;

		for(i=0; i< no_dimension; ++i)
			fprintf(tree_ptr, "%lf %lf ", (*cur_Interval)[i][0], (*cur_Interval)[i][1]);
//		fprintf(tree_ptr, "%1.0lf %d %d\n", (*cur_Node).no_Visit, (*cur_Node).ID_Self, (*cur_Node).ID_Parent);
		fprintf(tree_ptr, "%1.0lf %d %d (%d, %d)\n", (*cur_Node).no_Visit, (*cur_Node).ID_Self, (*cur_Node).ID_Parent, (*cur_Node).Dimension, (*cur_Node).pseudo_Dimension);
	}
	else
	{
		for(i=0; i< no_dimension; ++i)
			fprintf(tree_ptr, "%lf %lf ", (*cur_Interval)[i][0], (*cur_Interval)[i][1]);
//		fprintf(tree_ptr, "%1.0lf %d %d\n", (*cur_Node).no_Visit, (*cur_Node).ID_Self, (*cur_Node).ID_Parent);
		fprintf(tree_ptr, "%1.0lf %d %d (%d. %d)\n", (*cur_Node).no_Visit, (*cur_Node).ID_Self, (*cur_Node).ID_Parent, (*cur_Node).Dimension, (*cur_Node).pseudo_Dimension);

	}
	return;
}

//Function to print out the Tree
void Record_Cluster_Tree_Write(Cluster_Tree *cur_Tree, char *tree_filename)
{
	FILE *tree_ptr;

	tree_ptr = fopen(tree_filename, "w");

	fprintf(tree_ptr, "%d\n", (*cur_Tree).no_Dimension);

	Cluster_Tree_SearchInterval_Set(cur_Tree);

	Record_Cluster_Node_Write((*cur_Tree).Root, &(*cur_Tree).cur_Interval, (*cur_Tree).no_Dimension, tree_ptr);

	fclose(tree_ptr);

	return;
}
void preOrder_Write_Into_Fstream(Cluster_Node *cur_Node, double ***cur_Interval,
		ostream &file_out, ostream &file_out_leaf, int dim, int axis_range, double *LBound, double *UBound)
{
	double min_bound, max_bound;
	    if((*cur_Node).pseudo_Dimension != -1)
	    {
			min_bound = (*cur_Interval)[(*cur_Node).pseudo_Dimension][0];
			max_bound = (*cur_Interval)[(*cur_Node).pseudo_Dimension][1];
			file_out<<"["<<(*cur_Interval)[(*cur_Node).pseudo_Dimension][0]<<",\t"<<(*cur_Interval)[(*cur_Node).pseudo_Dimension][1]<<"]\t"
					<< setw(4) << setfill(' ')<<(*cur_Node).ID_Self<<">"
					<<setw(4) << setfill(' ')<<(*cur_Node).ID_Parent
					<<setw(10) << setfill(' ')<<(*cur_Node).no_Visit
					<<"\t("<<setw(2)<<  setfill(' ')<<(*cur_Node).pseudo_Dimension<<",\t"
					<<setw(2)<<  setfill(' ')<<(*cur_Node).Dimension<<")\t";
			file_out<<(*cur_Node).Optimal_Fitness<<"\t:\t";
			for(int j= 0; j < dim; j++)
				file_out<<(*cur_Node).Optimal_Data[j]<<"\t";
			file_out<<"|\t";
			for(int j= 0; j < dim; j++)
			{
				double tmp_pop = (*cur_Node).Optimal_Data[j] / (double)(axis_range - 1) * (UBound[j] - LBound[j]) + LBound[j];
				file_out<<tmp_pop<<"\t";
			}
			file_out<<endl;
			if((*cur_Node).Child_Left != NULL)
			{
				(*cur_Interval)[(*cur_Node).pseudo_Dimension][0] = min_bound;
				(*cur_Interval)[(*cur_Node).pseudo_Dimension][1] = (*cur_Node).Threshold;
				preOrder_Write_Into_Fstream((*cur_Node).Child_Left, cur_Interval, file_out, file_out_leaf, dim, axis_range, LBound, UBound);
			}

			if((*cur_Node).Child_Right!=NULL)
			{
				(*cur_Interval)[(*cur_Node).pseudo_Dimension][0] = (*cur_Node).Threshold;
				(*cur_Interval)[(*cur_Node).pseudo_Dimension][1] = max_bound;
				preOrder_Write_Into_Fstream((*cur_Node).Child_Right, cur_Interval, file_out, file_out_leaf, dim, axis_range, LBound, UBound);
			}
			(*cur_Interval)[(*cur_Node).pseudo_Dimension][0] = min_bound;
			(*cur_Interval)[(*cur_Node).pseudo_Dimension][1] = max_bound;
		}else
			if((*cur_Node).pseudo_Dimension == -1)
			{
				for(int j = 0; j < dim; j++)
				{
					file_out_leaf<<"["<<(*cur_Interval)[j][0]<<",\t"<<(*cur_Interval)[j][1]<<"]\t";
				}
				file_out_leaf<< setw(4) << setfill(' ')<<(*cur_Node).ID_Self<<"\t>\t"
						<<setw(4) << setfill(' ')<<(*cur_Node).ID_Parent
						<<setw(10) << setfill(' ')<<(*cur_Node).no_Visit
						<<"\t("<<setw(2)<<  setfill(' ')<<(*cur_Node).pseudo_Dimension<<",\t"
						<<setw(2)<<  setfill(' ')<<(*cur_Node).Dimension<<")\t";
				file_out_leaf<<(*cur_Node).Optimal_Fitness<<"\t:\t";
				for(int j= 0; j < dim; j++)
					file_out_leaf<<(*cur_Node).Optimal_Data[j]<<"\t";
				file_out_leaf<<"|\t";
				for(int j= 0; j < dim; j++)
				{
					double tmp_pop = (*cur_Node).Optimal_Data[j] / (double)(axis_range - 1) * (UBound[j] - LBound[j]) + LBound[j];
					file_out_leaf<<tmp_pop<<"\t";
				}
				file_out_leaf<<endl;
			}
}
void preOrder_Write_Into_File(Cluster_Tree *cur_Tree, double ***cur_Interval, const char *filename,
		const char *filename_leaf,	int func, int run, int maxLeaf, int dim, int axis_range, double *LBound, double *UBound)
{
	std::ofstream File_write_out(filename);
	std::ofstream File_write_out_leaf(filename_leaf);
	File_write_out<<maxLeaf<<endl;
	File_write_out_leaf<<"Leaf Node:\t"<<maxLeaf<<endl;
	File_write_out_leaf<<"Node UsedAfterIni:\t"<<No_Leaf_Initialization<<endl;
	File_write_out_leaf<<"Mean Probability:\t"<<Mutate_Probability<<endl;
	File_write_out_leaf<<"Mean AxisRange:\t"<<Mutate_On_Axis_Range<<endl;
	File_write_out_leaf<<"Mean NearestSpace:\t"<<Mutate_To_Nearest_Space<<endl;
	File_write_out_leaf<<"Max NoVisit:\t"<<Max_No_Visit<<endl;
	
	/*File_write_out_leaf << maxLeaf << endl;
	File_write_out_leaf << No_Leaf_Initialization << endl;
	File_write_out_leaf << Mutate_Probability << endl;
	File_write_out_leaf << Mutate_On_Axis_Range << endl;
	File_write_out_leaf <<  Mutate_To_Nearest_Space << endl;
	File_write_out_leaf << Max_No_Visit << endl;*/

	Cluster_Tree_SearchInterval_Set(cur_Tree);
	preOrder_Write_Into_Fstream((*cur_Tree).Root, cur_Interval, File_write_out, File_write_out_leaf, dim, axis_range, LBound, UBound);
	File_write_out_leaf.close();
	File_write_out.close();
}

void preOrder_Write_Into_Fstream(Cluster_Node *cur_Node, double ***cur_Interval,
	ostream &file_out_leaf, int dim, int axis_range, double *LBound, double *UBound)
{
	double min_bound, max_bound;
	if ((*cur_Node).pseudo_Dimension != -1)
	{
		min_bound = (*cur_Interval)[(*cur_Node).pseudo_Dimension][0];
		max_bound = (*cur_Interval)[(*cur_Node).pseudo_Dimension][1];
		if ((*cur_Node).Child_Left != NULL)
		{
			(*cur_Interval)[(*cur_Node).pseudo_Dimension][0] = min_bound;
			(*cur_Interval)[(*cur_Node).pseudo_Dimension][1] = (*cur_Node).Threshold;
			preOrder_Write_Into_Fstream((*cur_Node).Child_Left, cur_Interval, file_out_leaf, dim, axis_range, LBound, UBound);
		}

		if ((*cur_Node).Child_Right != NULL)
		{
			(*cur_Interval)[(*cur_Node).pseudo_Dimension][0] = (*cur_Node).Threshold;
			(*cur_Interval)[(*cur_Node).pseudo_Dimension][1] = max_bound;
			preOrder_Write_Into_Fstream((*cur_Node).Child_Right, cur_Interval, file_out_leaf, dim, axis_range, LBound, UBound);
		}
		(*cur_Interval)[(*cur_Node).pseudo_Dimension][0] = min_bound;
		(*cur_Interval)[(*cur_Node).pseudo_Dimension][1] = max_bound;
	}
	else
		if ((*cur_Node).pseudo_Dimension == -1)
		{
			for (int j = 0; j < dim; j++)
			{
				file_out_leaf << "[" << (*cur_Interval)[j][0] << ",\t" << (*cur_Interval)[j][1] << "]\t";
			}
			file_out_leaf << setw(4) << setfill(' ') << (*cur_Node).ID_Self << "\t>\t"
				<< setw(4) << setfill(' ') << (*cur_Node).ID_Parent
				<< setw(10) << setfill(' ') << (*cur_Node).no_Visit
				<< "\t(" << setw(2) << setfill(' ') << (*cur_Node).pseudo_Dimension << ",\t"
				<< setw(2) << setfill(' ') << (*cur_Node).Dimension << ")\t";
			file_out_leaf << (*cur_Node).Optimal_Fitness << "\t:\t";
			for (int j = 0; j < dim; j++)
				file_out_leaf << (*cur_Node).Optimal_Data[j] << "\t";
			file_out_leaf << "|\t";
			for (int j = 0; j < dim; j++)
			{
				double tmp_pop = (*cur_Node).Optimal_Data[j] / (double)(axis_range - 1) * (UBound[j] - LBound[j]) + LBound[j];
				file_out_leaf << tmp_pop << "\t";
			}
			file_out_leaf << endl;
		}
}
void preOrder_Write_Into_File(Cluster_Tree *cur_Tree, double ***cur_Interval, 
	const char *filename_leaf, int func, int run, int maxLeaf, int dim, int axis_range, double *LBound, double *UBound)
{
	std::ofstream File_write_out_leaf(filename_leaf);
	File_write_out_leaf << "Leaf Node:\t" << maxLeaf << endl;
	File_write_out_leaf << "Node UsedAfterIni:\t" << No_Leaf_Initialization << endl;
	File_write_out_leaf << "Mean Probability:\t" << Mutate_Probability << endl;
	File_write_out_leaf << "Mean AxisRange:\t" << Mutate_On_Axis_Range << endl;
	File_write_out_leaf << "Mean NearestSpace:\t" << Mutate_To_Nearest_Space << endl;
	File_write_out_leaf << "Max NoVisit:\t" << Max_No_Visit << endl;

	/*File_write_out_leaf << maxLeaf << endl;
	File_write_out_leaf << No_Leaf_Initialization << endl;
	File_write_out_leaf << Mutate_Probability << endl;
	File_write_out_leaf << Mutate_On_Axis_Range << endl;
	File_write_out_leaf <<  Mutate_To_Nearest_Space << endl;
	File_write_out_leaf << Max_No_Visit << endl;*/

	Cluster_Tree_SearchInterval_Set(cur_Tree);
	preOrder_Write_Into_Fstream((*cur_Tree).Root, cur_Interval, File_write_out_leaf, dim, axis_range, LBound, UBound);
	File_write_out_leaf.close();
}