#ifndef _SPECIES_DATA_MANAGER_
#define _SPECIES_DATA_MANAGER_

#include <map>
#include <string>
#include <vector>
using namespace std;

class VariableManager;
class PotentialManager;

class SpeciesDataManager
{
	public:
		~SpeciesDataManager();

		void initPotentialManager(string fileName, const vector<string>& variableList);
		void setOutputLoc(const char*);
		void setMotifNetwork(const char*);
		void setModules(unordered_map<int, int>& modules);

		VariableManager* getVariableManager();
		PotentialManager* getPotentialManager();
		const char* getOutputLoc();
		SlimFactor* getFactor(int varID);

		double computePriors(vector<int>& regulatorList, double beta1, double beta2);

		double getExistingParentsPrior(int targetID);

		double getEdgeProb(int regID, int targetID);

	private:
		PotentialManager* potMgr;
		char outputLoc[1024];
		unordered_map<int,unordered_map<int,double>*> motifNetwork;
		unordered_map<int, SlimFactor*> factors;
		unordered_map<int, double> emptyNeighborhoodPriors;
		unordered_map<int, unordered_map<int, double>> edgePresenceProbs;
		unordered_map<int, int> modules;

		double computeTargetEdgePriors(int targetID, vector<int>& regulatorList, double beta1, double beta2);
		double getEdgePrior(int tfID, int targetID, double beta1, double beta2);
};
#endif
