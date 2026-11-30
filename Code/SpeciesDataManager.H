#ifndef _SPECIES_DATA_MANAGER_
#define _SPECIES_DATA_MANAGER_

#include <map>
#include <string>
#include <vector>
#include "ModuleManager.H"
using namespace std;

class VariableManager;
class PotentialManager;
class SlimFactor;

class SpeciesDataManager
{
	public:
		~SpeciesDataManager();

		void initPotentialManager(string fileName, const vector<string>& variableList);
		void setOutputLoc(const char*);
		void setMotifNetwork(const char*);
		void setModules(unordered_map<string, int>& modules);
		double rebuildModules();
		double computeGraphScore(double moduleWeight);

		VariableManager* getVariableManager();
		PotentialManager* getPotentialManager();
		const char* getOutputLoc();
		SlimFactor* getFactor(int varID);

		double computeEmptyGraphScore(vector<int>& regulatorList, double beta1, double beta2);
		double resetGraph(vector<int>& regulatorList, double beta1, double beta2);

		void computeCandidateScores(int targetID, int maxFactorSize, vector<int>& regulatorList, unordered_map<int, double>& scores, unordered_map<int, double>& scoreImprovements);

		void addParent(int regID, int targetID, double newScore);

	private:
		PotentialManager* potMgr;
		char outputLoc[1024];
		unordered_map<int,unordered_map<int,double>*> motifNetwork;
		unordered_map<int, SlimFactor*> factors;
		unordered_map<int, double> emptyGraphEdgeScores;
		unordered_map<int, unordered_map<int, double>> edgePriors;
		ModuleManager moduleManager;

		double computeFactorScore(SlimFactor* factor, double moduleWeight);
		double getCurrentParentsEdgeScore(int targetID, double moduleWeight = 4.0);
		double computeEmptyGraphEdgeScores(int targetID, vector<int>& regulatorList, double beta1, double beta2);
		double getEdgePrior(int tfID, int targetID, double beta1, double beta2);
};
#endif
