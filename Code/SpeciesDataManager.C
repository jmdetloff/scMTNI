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
#include <algorithm>
#include <fstream>
#include <utility>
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
SpeciesDataManager::setModules(unordered_map<string, int>& inModules)
{
	unordered_map<int, int> assignments;

	VariableManager *varManager = potMgr->getVariableManager();

	for (auto& assignment : inModules) {
		Variable* var = varManager->getVariable(assignment.first);
		if (var == nullptr) {
			continue;
		}
		assignments[var->getID()] = assignment.second;
	}
	moduleManager.setModules(std::move(assignments), factors);
}

double
SpeciesDataManager::rebuildModules()
{
	DistanceManager* distanceManager = potMgr->getDistanceManager();
	Matrix* correlationDistances = distanceManager->getCorrelationDistances();
	distanceManager->updateSharedParentDistances(factors, correlationDistances->getRowCnt());
	moduleManager.rebuildModules(*correlationDistances, *distanceManager->getSharedParentDistances(), factors);

	double totalScore = 0.0;
	for (Variable* target : getVariableManager()->getVariableSet()) {
		SlimFactor* factor = getFactor(target->getID());
		factor->mbScore = computeFactorScore(factor, 4.0);
		totalScore += factor->mbScore;
	}
	return totalScore;
}

double
SpeciesDataManager::computeGraphScore(double moduleWeight)
{
	double totalScore = 0.0;
	for (Variable* target : getVariableManager()->getVariableSet()) {
		totalScore += computeFactorScore(getFactor(target->getID()), moduleWeight);
	}
	return totalScore;
}

double
SpeciesDataManager::computeFactorScore(SlimFactor* factor, double moduleWeight)
{
	vector<int> parentIDs(factor->mergedMB.begin(), factor->mergedMB.end());
	return potMgr->computeLL(factor->fId, parentIDs)
	    + getCurrentParentsEdgeScore(factor->fId, moduleWeight);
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
SpeciesDataManager::getCurrentParentsEdgeScore(int targetID, double moduleWeight)
{
	SlimFactor *targetFactor = getFactor(targetID);

	double existingParentPlus = 0;
	double existingParentMinus = 0;
	for (int regID : targetFactor->mergedMB) {
		double edgePrior = edgePriors[regID][targetID];
		double moduleContrib = moduleManager.getModuleContrib(regID, targetID, moduleWeight);

		double edgeProb = 1 / (1 + exp(-1 * (edgePrior + moduleContrib)));
		edgeProb = (edgeProb < 1e-6) ? 1e-6 : edgeProb;
		edgeProb = (edgeProb == 1) ? 1 - 1e-6 : edgeProb;

		double edgeProbOld = 1 / (1 + exp(-1 * edgePrior));
		edgeProbOld = (edgeProbOld < 1e-6) ? 1e-6 : edgeProbOld;
		edgeProbOld = (edgeProbOld == 1) ? 1 - 1e-6 : edgeProbOld;

		existingParentMinus += log(1 - edgeProbOld);
		existingParentPlus += log(edgeProb);
	}

	return emptyGraphEdgeScores[targetID] + existingParentPlus - existingParentMinus;
}

void
SpeciesDataManager::computeCandidateScores(int targetID, int maxFactorSize, vector<int>& regulatorList, unordered_map<int, double>& scores, unordered_map<int, double>& scoreImprovements)
{
	SlimFactor *targetFactor = getFactor(targetID);

	// Ensure that the target is present in this species' dataset.
	if (targetFactor == nullptr) {
		return;
	}

	// If the target already has the max num edges, no need to test new candidates.
	if (targetFactor->mergedMB.size() >= maxFactorSize) {
		return;
	}

    // Collect the current set of parents
    vector<int> parentIDs;
	for (int parentID : targetFactor->mergedMB) {
		parentIDs.push_back(parentID);
	}

	// Collect all the candidate parents
	vector<int> candidateParents;
	for (int regID : regulatorList) {

		if (targetID == regID) {
			continue;
		}

		if (targetFactor->mergedMB.find(regID) != targetFactor->mergedMB.end()) {
			continue;
		}

		SlimFactor *regFactor = getFactor(regID);
		if (regFactor == nullptr) {
			continue;
		}

		candidateParents.push_back(regID);
	}

	unordered_map<int, double> candidatePLLs;
	potMgr->computeLLs(targetID, parentIDs, candidateParents, candidatePLLs);

	double existingParentsScore = getCurrentParentsEdgeScore(targetID);

	for (int regulatorID : candidateParents) {
		double edgePrior = edgePriors[regulatorID][targetID];
		double moduleContrib = moduleManager.getModuleContrib(regulatorID, targetID, 4);

		double candidateEdgeProb = 1 / (1 + exp(-1 * (edgePrior + moduleContrib)));
		candidateEdgeProb = (candidateEdgeProb < 1e-6) ? 1e-6 : candidateEdgeProb;
		candidateEdgeProb = (candidateEdgeProb == 1) ? 1 - 1e-6 : candidateEdgeProb;

		double candidateEdgeProbOld = 1 / (1 + exp(-1 * edgePrior));
		candidateEdgeProbOld = (candidateEdgeProbOld < 1e-6) ? 1e-6 : candidateEdgeProbOld;
		candidateEdgeProbOld = (candidateEdgeProbOld == 1) ? 1 - 1e-6 : candidateEdgeProbOld;

		double candidatePlus = log(candidateEdgeProb);
		double candidateMinus = log(1 - candidateEdgeProbOld);
		double candidatePrior = existingParentsScore + candidatePlus - candidateMinus;

        double newScore = candidatePLLs[regulatorID] + candidatePrior;
        scores[regulatorID] = newScore;
        scoreImprovements[regulatorID] = newScore - targetFactor->mbScore;
    }
}

void
SpeciesDataManager::addParent(int regID, int targetID, double newScore)
{
	SlimFactor *targetFactor = getFactor(targetID);
	bool added = targetFactor->mergedMB.insert(regID).second;
	targetFactor->mbScore = newScore;

	double conditionalVariance = 0;
	double conditionalBias = 0;
	unordered_map<int, double> weights;
	potMgr->computePotentialMBCovMean(targetFactor, conditionalVariance, conditionalBias, weights);
	targetFactor->weights.assign(weights.begin(), weights.end());
	sort(targetFactor->weights.begin(), targetFactor->weights.end());

	if (added) {
		moduleManager.addParent(regID, targetID);
	}
}

double
SpeciesDataManager::resetGraph(vector<int>& regulatorList, double beta1, double beta2)
{
	for (Variable* target : getVariableManager()->getVariableSet()) {
		SlimFactor* factor = getFactor(target->getID());
		factor->mergedMB.clear();
		factor->weights.clear();
	}
	moduleManager.clearEdgeCounts();
	return computeEmptyGraphScore(regulatorList, beta1, beta2);
}

double
SpeciesDataManager::computeEmptyGraphScore(vector<int>& regulatorList, double beta1, double beta2)
{
	emptyGraphEdgeScores.clear();
	edgePriors.clear();

	VariableManager *varMgr = getVariableManager();
	vector<Variable*>& variableSet = varMgr->getVariableSet();

	double initialScore = 0;

	for (int i = 0; i < variableSet.size(); i++) {
		Variable *target = variableSet[i];
		int targetID = target->getID();
		double pll = potMgr->computeUnivariateLL(targetID);
		double edgeScores = computeEmptyGraphEdgeScores(targetID, regulatorList, beta1, beta2);
		emptyGraphEdgeScores[targetID] = edgeScores;
		SlimFactor *sFactor = getFactor(targetID);
		sFactor->mbScore = pll + edgeScores;
		initialScore += pll + edgeScores;
	}

	return initialScore;
}

double
SpeciesDataManager::computeEmptyGraphEdgeScores(int targetID, vector<int>& regulatorList, double beta1, double beta2)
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
		edgePriors[regID][targetID] = initPrior;

		double initProb = 1 / (1 + exp(-1 * initPrior));

		// Don't allow prob to be 1 or 0.
		initProb = (initProb < 1e-6) ? 1e-6 : initProb;
		initProb = (initProb == 1) ? 1 - 1e-6 : initProb;

		neighborhoodPrior += log(1 - initProb);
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
