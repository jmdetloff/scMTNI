/*
 *  scMTNI: single-cell Multi-Task learning Network Inference
 *   Copyright 2022 Shilu Zhang (szhang256@wisc.edu) and  Sushmita Roy (sroy@biostat.wisc.edu)
 *
 *   Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files (the "Software"), to deal in the Software without restriction, 
 *   including without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is furnished to do so, 
 *   subject to the following conditions:
 *
 *   The above copyright notice and this permission notice shall be included in all copies or substantial portions of the Software.
 *
 *   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. 
 *   IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
 *   */
#include <string.h>
#include <fstream>
#include "Variable.H"
#include "Error.H"
#include "VariableManager.H"
#include "PotentialManager.H"
#include "SlimFactor.H"
#include "SpeciesDataManager.H"

SpeciesDataManager::~SpeciesDataManager()
{
	for(auto fIter = factors.begin(); fIter != factors.end(); fIter++) {
		delete fIter->second;
	}
}

SlimFactor*
SpeciesDataManager::getFactor(int varID)
{
	return factors[varID];
}

void
SpeciesDataManager::initPotentialManager(string fileName, const vector<string>& variableList)
{
	potMgr = new PotentialManager;
	potMgr->loadEvidenceFromTable(fileName, variableList);

	VariableManager *varManager = potMgr->getVariableManager();
	vector<Variable*>& variableSet = varManager->getVariableSet();

    for(int i = 0; i < variableSet.size(); i++) {
		Variable *var = variableSet[i];
		SlimFactor* sFactor = new SlimFactor;
		sFactor->fId = var->getID();
		factors[sFactor->fId] = sFactor;
	}
}

void
SpeciesDataManager::setOutputLoc(const char* aPtr)
{
	strcpy(outputLoc, aPtr);
}

void
SpeciesDataManager::setModules(unordered_map<int, int>& inModules)
{
	modules = inModules;
}

void
SpeciesDataManager::setMotifNetwork(const char* aPtr)
{
	VariableManager* varMgr = potMgr->getVariableManager();

	ifstream inFile(aPtr);
	char buffer[1024];
	while(inFile.good())
	{
		inFile.getline(buffer,1024);
		if(strlen(buffer)<=0)
		{
			continue;
		}

		char* tok=strtok(buffer,"\t");
		int tokCnt=0;
		string tfName;
		string tgtName;
		double score=0;

		while(tok!=NULL)
		{
			if(tokCnt==0)
			{
				tfName.append(tok);
			}
			else if(tokCnt==1)
			{
				tgtName.append(tok);
			}	
			else if(tokCnt==2)
			{
				score=atof(tok);
			}
			tok=strtok(NULL,"\t");
			tokCnt++;
		}

		Variable* regulator = varMgr->getVariable(tfName);
		Variable* target = varMgr->getVariable(tgtName);
		if(regulator == nullptr || target == nullptr) {
			continue;
		}

		int tfID = regulator->getID();
		int tgtID = target->getID();

        unordered_map<int,double>* tgtSet=NULL;
		if(motifNetwork.find(tfID)==motifNetwork.end())
		{
			tgtSet=new unordered_map<int,double>;
			motifNetwork[tfID]=tgtSet;
		}
		else
		{
			tgtSet=motifNetwork[tfID];
		}
		(*tgtSet)[tgtID]=score;
	}
	cout << "motifNetwork.size() = " << motifNetwork.size() << endl;
	inFile.close();
}
	
VariableManager*
SpeciesDataManager::getVariableManager()
{
	return potMgr->getVariableManager();
}

PotentialManager*
SpeciesDataManager::getPotentialManager()
{
	return potMgr;
}

const char*
SpeciesDataManager::getOutputLoc()
{
	return outputLoc;
}

double
SpeciesDataManager::getExistingParentsPrior(int targetID)
{
	SlimFactor *targetFactor = getFactor(targetID);

	double existingParentPlus = 0;
	double existingParentMinus = 0;
	for (auto mIter = targetFactor->mergedMB.begin(); mIter != targetFactor->mergedMB.end(); mIter++) {
		double p = edgePresenceProbs[*mIter][targetID];
		if (p == 0 || p == 1) {
			continue;
		}
		existingParentMinus += log(1 - p);
		existingParentPlus += log(p);
	}

	return emptyNeighborhoodPriors[targetID] + existingParentPlus - existingParentMinus;
}

double
SpeciesDataManager::getEdgeProb(int regID, int targetID)
{
	return edgePresenceProbs[regID][targetID];
}

double
SpeciesDataManager::computePriors(vector<int>& regulatorList, double beta1, double beta2)
{
	emptyNeighborhoodPriors.clear();
	edgePresenceProbs.clear();

	VariableManager *varMgr = getVariableManager();
	vector<Variable*>& variableSet = varMgr->getVariableSet();

	double initialScore = 0;

	for (int i = 0; i < variableSet.size(); i++) {
		Variable *target = variableSet[i];
		int targetID = target->getID();
		double pll = potMgr->computeUnivariateLL(targetID);
		double priorScore = computeTargetEdgePriors(targetID, regulatorList, beta1, beta2);
		emptyNeighborhoodPriors[targetID] = priorScore;
		SlimFactor *sFactor = getFactor(targetID);
		sFactor->mbScore = pll + priorScore;
		initialScore += pll + priorScore;
	}

	return initialScore;
}

double
SpeciesDataManager::computeTargetEdgePriors(int targetID, vector<int>& regulatorList, double beta1, double beta2)
{
    VariableManager *vMgr = getVariableManager();
    double neighborhoodPrior = 0;
    for (int i = 0; i < regulatorList.size(); i++) {
        int regID = regulatorList[i];
        Variable *regulatorVar = vMgr->getVariable(regID);

        // Confirm that the regulator exists in this species' dataset, and that it isnt the target.
        if (regulatorVar == nullptr || regID == targetID) {
            continue;
        }

        double initPrior = getEdgePrior(regID, targetID, beta1, beta2);

		initPrior = 1 / (1 + exp(-1 * initPrior));

		// Don't allow prior to be 1 or 0.
		initPrior = (initPrior < 1e-6) ? 1e-6 : initPrior;
		initPrior = (initPrior == 1) ? 1 - 1e-6 : initPrior;

        edgePresenceProbs[regID][targetID] = initPrior;
        neighborhoodPrior += log(1 - initPrior);
    }
    return neighborhoodPrior;
}

double
SpeciesDataManager::getEdgePrior(int tfID, int targetID, double beta1, double beta2)
{
    double motifweight = 0;

    // Pull weight from the motif network, if it exists.
    if (motifNetwork.find(tfID) != motifNetwork.end()) {
        unordered_map<int, double> *values = motifNetwork[tfID];
        if (values->find(targetID) != values->end()) {
            motifweight = (*values)[targetID];
        }
    }

    double fwt = motifweight * beta2;
	return beta1 + fwt;
}

double
SpeciesDataManager::getModuleContrib(int regID, int targetID)
{
	int moduleID = modules[targetID];

	auto degreeIter = moduleIndegree.find(moduleID);
	if (degreeIter == moduleIndegree.end()) {
		return 0;
	}

	unordered_map<string,int>* moddegree = degreeIter->second;

	auto regIter = moddegree->find(tfName);
	if(regIter == moddegree->end()) {
		return 0;
	}

	int degree = regIter->second;
	int regDegree = 0;

	auto outDegreeIter = regulatorModuleOutdegree.find(tfName);
	if(outDegreeIter != regulatorModuleOutdegree.end()) {
		regDegree = outDegreeIter->second;
	}

	double contrib= ((double) degree) / ((double) regDegree);
	return beta_motif * contrib;
}
