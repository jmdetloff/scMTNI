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
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <math.h>
#include <string>
#include <vector>
#include <utility>
#include <chrono>
#include <unistd.h>

#include "Error.H"
#include "Variable.H"
#include "VariableManager.H"
#include "SlimFactor.H"
#include "PotentialManager.H"
#include "MetaMove.H"
#include "Utils.H"
#include "SpeciesDistance.H"
#include "SpeciesDataManager.H"
#include "MetaLearner.H"
#include "ModulesReader.H"

using namespace std::chrono;
using namespace std;

MetaLearner::MetaLearner()
{
    convThreshold = 1e-4;
    beta1 = -0.9;
    beta2 = 4.0;
    INDEP = false;
    initGlobalScore = 0;
}

MetaLearner::~MetaLearner()
{
    variableList.clear();
    targetList.clear();
    regulatorList.clear();
}

int MetaLearner::setInputFName(const char *aFName)
{
    inputFName = aFName;
    return 0;
}

void MetaLearner::setModulesPath(const char *aFName)
{
    modulesPath = aFName;
}

int MetaLearner::setMaxFactorSize(int aVal)
{
    maxFactorSize = aVal;
    return 0;
}

int MetaLearner::setINDEP()
{
    INDEP = true;
    return 0;
}

int MetaLearner::setConvergenceThreshold(double aVal)
{
    convThreshold = aVal;
    return 0;
}

void MetaLearner::setRegulatorList(const char *aFName)
{
    ifstream inFile(aFName);
    string buffer;
    while (inFile.good()) {
        getline(inFile, buffer);
        if (buffer.length() <= 0) {
            continue;
        }
        int varIndex = addVariable(buffer);
        regulatorList.push_back(varIndex);
    }
    inFile.close();
}

void MetaLearner::setTargetList(const char *aFName)
{
    ifstream inFile(aFName);
    string buffer;
    while (inFile.good()) {
        getline(inFile, buffer);
        if (buffer.length() <= 0) {
            continue;
        }
        int varIndex = addVariable(buffer);
        targetList.push_back(varIndex);
    }
    inFile.close();
}

int MetaLearner::addVariable(string varName)
{
    vector<string>::iterator iter = find(variableList.begin(), variableList.end(), varName);

    // If the variable already exists, just return its index.
    if (iter != variableList.end()) {
        return distance(variableList.begin(), iter);
    }

    // Otherwise append it.
    variableList.push_back(varName);
    return variableList.size() - 1;
}

int MetaLearner::setSpeciesDistances(SpeciesDistance *aPtr)
{
    speciesData = aPtr;
    speciesData->setSpeciesNameIDMap(speciesNameIDMap);
    return 0;
}

int MetaLearner::setBeta1(double b1)
{
    beta1 = b1;
    return 0;
}

int MetaLearner::setBeta2(double b2)
{
    beta2 = b2;
    return 0;
}

void MetaLearner::process_mem_usage(double &vm_usage, double &resident_set)
{
    vm_usage = 0.0;
    resident_set = 0.0;

    // the two fields we want
    unsigned long vsize;
    long rss;
    {
        std::string ignore;
        std::ifstream ifs("/proc/self/stat", std::ios_base::in);
        ifs >> ignore >> ignore >> ignore >> ignore >> ignore >> ignore >> ignore >> ignore >> ignore >> ignore >> ignore >> ignore >> ignore >> ignore >> ignore >> ignore >> ignore >> ignore >> ignore >> ignore >> ignore >> ignore >> vsize >> rss;
    }

    long page_size_kb = sysconf(_SC_PAGE_SIZE) / 1024; // in case x86-64 is configured to use 2MB pages
    vm_usage = vsize / 1024.0 / 1024.0;                // MB
    resident_set = rss * page_size_kb;
}

int MetaLearner::init()
{
    cout << "MetaLearner::init() read:" << inputFName << endl;

    unordered_map<string, unordered_map<string, int>> modules;
    if (!modulesPath.empty()) {
        modules = ModulesReader::readModules(modulesPath);
    }

    ifstream inFile(inputFName);
    string buffer;

    while (inFile.good()) {
        getline(inFile, buffer);

        if (buffer.empty() || buffer.find("#") == 0) {
            continue;
        }

        // strip trailing newlines
        buffer.erase(buffer.find_last_not_of(" \n\r\t") + 1);

        vector<string> strs = Utils::split(buffer, '\t');
        string speciesName = strs[0];

        initSpeciesData(speciesName, strs[1], strs[2], strs[3], modules[speciesName]);
    }
    inFile.close();
    cout << "-------------------------------------------------------------" << endl;
    return 0;
}

void MetaLearner::initSpeciesData(string speciesName, string tableFileName, string outputLoc, string motifNetwork, unordered_map<string, int> modules)
{
    char foldOutputDirCmd[1024];
    sprintf(foldOutputDirCmd, "mkdir -p %s", outputLoc.c_str());
    system(foldOutputDirCmd);

    SpeciesDataManager *spMgr = new SpeciesDataManager;
    spMgr->initPotentialManager(tableFileName, variableList);
    spMgr->setOutputLoc(outputLoc.c_str());
    spMgr->setMotifNetwork(motifNetwork.c_str());
    spMgr->setModules(modules);
    speciesDataSet.push_back(spMgr);

    int datasetID = speciesDataSet.size() - 1;
    speciesNameIDMap[speciesName] = datasetID;

    initGlobalScore += spMgr->computeEmptyGraphScore(regulatorList, beta1, beta2);

    cout << datasetID << "=" << speciesName << " motifNetwork=" << motifNetwork << endl;
}

void MetaLearner::start()
{
    auto start = high_resolution_clock::now();
    cout << "MetaLearner::start" << endl;
    cout << "Regulator Count: " << regulatorList.size() << " Target Count: " << targetList.size() << endl;

    double currGlobalScore = initGlobalScore;

    if (!INDEP) {
        precomputeEmptyGraphPrior();
        speciesData->createConditionSets();
    }

    bool clearGraphAfterRefiningModules = false;
    const int maxPasses = clearGraphAfterRefiningModules ? 10 : 10;

    for (int pass = 0; pass < maxPasses; ++pass) {
        bool converged = false;
        for (int iter = 0; iter < 100 && !converged; ++iter) {
            vector<MetaMove> moves = INDEP ? collectMoves_INDEP() : collectMoves();

            double scoreChange = 0;
            double priorChange = 0;
            makeMoves(moves, scoreChange, priorChange);
            currGlobalScore += scoreChange;
            converged = scoreChange <= convThreshold;

            double vm, rss;
            process_mem_usage(vm, rss);
            cout << "PASS " << pass + 1 << " ITERATION " << iter << " newScore=" << currGlobalScore << " diffscore=" << scoreChange << " priorChange=" << priorChange << " successfulMoves=" << moves.size() << endl;
        }

        if (!converged) {
            break;
        }

        // In restart mode, refine only when another pass can fit the new modules.
        if (clearGraphAfterRefiningModules && pass + 1 == maxPasses) {
            break;
        }

        double previousScore = currGlobalScore;
        currGlobalScore = 0.0;
        for (SpeciesDataManager* species : speciesDataSet) {
            currGlobalScore += species->rebuildModules();
        }

        double refinementChange = currGlobalScore - previousScore;
        cout << "PASS " << pass + 1 << " MODULE REFINEMENT newScore=" << currGlobalScore << " diffscore=" << refinementChange << endl;

        if (clearGraphAfterRefiningModules) {
            currGlobalScore = 0.0;
            for (SpeciesDataManager* species : speciesDataSet) {
                currGlobalScore += species->resetGraph(regulatorList, beta1, beta2);
            }
            if (!INDEP) {
                precomputeEmptyGraphPrior();
            }
            cout << "PASS " << pass + 1 << " GRAPH RESET newScore=" << currGlobalScore << endl;
            continue;
        }

        // A fresh sum can differ slightly from the accumulated score due to rounding.
        double scoreScale = fmax(1.0, fabs(previousScore));
        double tolerance = 64 * numeric_limits<double>::epsilon() * scoreScale;
        if (fabs(refinementChange) <= tolerance) {
            break;
        }
    }

    dumpAllGraphs(maxFactorSize);
    cout << "Final Score " << currGlobalScore << endl;
    double scoreWithoutModules = 0.0;
    for (SpeciesDataManager* species : speciesDataSet) {
        scoreWithoutModules += species->computeGraphScore(0.0);
    }
    cout << "Final Score (without modules) " << scoreWithoutModules << endl;
    showModelParameters();

    auto stop = high_resolution_clock::now();
    auto duration = duration_cast<microseconds>(stop - start);
    cout << "MetaLearner::start runtime: " << duration.count() << " ms" << endl;

    char scoreFName[1024];
    sprintf(scoreFName, "%s/scoreFile.txt", speciesDataSet[0]->getOutputLoc());

    ofstream sFile(scoreFName);
    sFile << currGlobalScore << endl;
    sFile.close();
}

void MetaLearner::precomputeEmptyGraphPrior()
{
    vector<int> edgeStatus(speciesNameIDMap.size(), 0);
    double prior = speciesData->getEdgeStatusProb(edgeStatus);
    double logPrior = log(prior);
    for (int i = 0; i < targetList.size(); i++) {
        int targetID = targetList[i];
        unordered_map<int, double> targetPriors;
        for (int j = 0; j < regulatorList.size(); j++) {
            int regulatorID = regulatorList[j];
            if (regulatorID == targetID) {
                targetPriors[regulatorID] = 0;
            } else {
                targetPriors[regulatorID] = logPrior;
            }    
        }
        edgePriors[targetID] = targetPriors;
    }
}

vector<MetaMove> MetaLearner::collectMoves()
{
    vector<MetaMove> moveSet;
    for (int i = 0; i < targetList.size(); i++) {
        int targetID = targetList[i];
        collectMovesForTarget(targetID, moveSet);
    }
    return moveSet;
}

void MetaLearner::collectMovesForTarget(int targetID, vector<MetaMove>& moveSet)
{
    int numSpecies = speciesNameIDMap.size();

    vector<unordered_map<int, double>> speciesScores(numSpecies);
    vector<unordered_map<int, double>> speciesScoreImprovements(numSpecies);

    for (int specID = 0; specID < numSpecies; specID++)
    {
        unordered_map<int, double> scores;
        unordered_map<int, double> scoreImprovements;
        SpeciesDataManager *sdm = speciesDataSet[specID];
        sdm->computeCandidateScores(targetID, maxFactorSize, regulatorList, scores, scoreImprovements);

        speciesScores[specID] = scores;
        speciesScoreImprovements[specID] = scoreImprovements;
    }

    // For each regulator, first we score the edge for each species individually, and then
    // we select the combination of edges that creates the best total score.

    unordered_map<int, double>& oldPriors = edgePriors[targetID];

    int bestConditionSetIndex = -1;
    int bestRegulatorID = -1;
    double bestTotalScoreImprovement = 0;

    for (int regulatorID : regulatorList) {

        if (targetID == regulatorID) {
            continue;
        }

        bool improvesAtLeastOneScore = false;
        vector<double> scoreImprovements(numSpecies);

        for (int specID = 0; specID < speciesNameIDMap.size(); specID++) {
            double scoreImprovement = speciesScoreImprovements[specID][regulatorID];
            if (scoreImprovement > 0) {
                improvesAtLeastOneScore = true;
                scoreImprovements[specID] = scoreImprovement;
            }
        }

        if (!improvesAtLeastOneScore) {
            continue;
        }

        // Decide which species should add this edge to maximize score improvement.
        double oldPrior = oldPriors[regulatorID];
        double totalImprovement = 0;
        int conditionSetIndex = -1;
        findBestConditionSet(oldPrior, scoreImprovements, totalImprovement, conditionSetIndex);

        // If we couldn't find a score improving configuration of edges, continue.
        if (conditionSetIndex == -1 || totalImprovement <= bestTotalScoreImprovement) {
            continue;
        }

        bestRegulatorID = regulatorID;
        bestConditionSetIndex = conditionSetIndex;
        bestTotalScoreImprovement = totalImprovement;
    }

    // If we didnt find a score improving regulator, so we wont make moves for this target.
    if (bestConditionSetIndex == -1) {
        return;
    }

    vector<vector<int>>& conditionSets = speciesData->getConditionSets();
    vector<int> &cset = conditionSets[bestConditionSetIndex];

    for (int i = 0; i < cset.size(); i++) {
        if (cset[i] == 0) {
            continue;
        }
        MetaMove move;
        move.setTFID(bestRegulatorID);
        move.setConditionSetInd(i);
        move.setTargetID(targetID);
        move.setTargetMBScore(speciesScores[i][bestRegulatorID]);
        move.setScoreImprovement(speciesScoreImprovements[i][bestRegulatorID]);
        moveSet.push_back(move);
    }
}

void MetaLearner::findBestConditionSet(double oldPrior, vector<double>& scoreImprovements, double& bestImprovement, int& conditionSetIndex)
{
    vector<vector<int>>& conditionSets = speciesData->getConditionSets();
    for (int i = 0; i < conditionSets.size(); i++) {
        vector<int> &conditionSet = conditionSets[i];

        bool valid = true;
        double netImprovement = 0;
        for (int i = 0; i < conditionSet.size(); i++) {
            if (conditionSet[i] == 1) {
                if (scoreImprovements[i] <= 0) {
                    valid = false;
                    break;
                }
                netImprovement += scoreImprovements[i];
            }
        }

        // Confirm configuration is valid
        if (valid == 0) {
            continue;
        }

        // compute the prior
        double ePrior = log(speciesData->getEdgeStatusProb(conditionSet));
        netImprovement += ePrior - oldPrior;

        if (netImprovement <= bestImprovement) {
            continue;
        }

        bestImprovement = netImprovement;
        conditionSetIndex = i;
    }
}

vector<MetaMove> MetaLearner::collectMoves_INDEP()
{
    vector<MetaMove> moveSet;
    for (int i = 0; i < targetList.size(); i++) {
        int targetID = targetList[i];
        for (int specID = 0; specID < speciesNameIDMap.size(); specID++) {
            MetaMove move;
            if (findBestIndependentMove(specID, targetID, move)) {
                moveSet.push_back(move);
            }
        }
    }
    return moveSet;
}

bool MetaLearner::findBestIndependentMove(int speciesID, int targetID, MetaMove& outMove)
{
    SpeciesDataManager *sdm = speciesDataSet[speciesID];

    unordered_map<int, double> scores;
    unordered_map<int, double> scoreImprovements;
    sdm->computeCandidateScores(targetID, maxFactorSize, regulatorList, scores, scoreImprovements);

    double bestImprovement = 0;
    int bestRegulatorID = -1;

    for (int regulatorID : regulatorList) {
        double scoreImprovement = scoreImprovements[regulatorID];
        if (scoreImprovement > bestImprovement) {
            bestImprovement = scoreImprovement;
            bestRegulatorID = regulatorID;
        }
    }

    if (bestRegulatorID == -1) {
        return false;
    }

    outMove.setConditionSetInd(speciesID);
    outMove.setTargetID(targetID);
    outMove.setTFID(bestRegulatorID);
    outMove.setTargetMBScore(scores[bestRegulatorID]);
    outMove.setScoreImprovement(scoreImprovements[bestRegulatorID]);

    return true;
}

void MetaLearner::makeMoves(vector<MetaMove>& moveSet, double& scoreChange, double& priorChange)
{
    map<pair<int, int>, vector<int>> affectedVarPairs;

    for (int m = 0; m < moveSet.size(); m++) {
        MetaMove& move = moveSet[m];

        int specID = move.getConditionSetInd();
        int regulatorID = move.getTFID();
        int targetID = move.getTargetID();

        SpeciesDataManager *sdm = speciesDataSet[specID];
        sdm->addParent(regulatorID, targetID, move.getTargetMBScore());

        pair<int, int> pairKey(regulatorID, targetID);

        if (affectedVarPairs.find(pairKey) == affectedVarPairs.end()) {
            affectedVarPairs[pairKey] = vector<int>(speciesNameIDMap.size(), 0);
        }

        vector<int>& newEdgeStatus = affectedVarPairs[pairKey];
        newEdgeStatus[specID] = 1;

        scoreChange += move.getScoreImprovement();
    }

    // In INDEP mode, there's no prior relating edges across species.
    if (INDEP) {
        return;
    }

    // Compute the change to the prior relating edges across species for each affected variable.

    double oldStructPrior = 0;
    double newStructPrior = 0;

    for (auto edgeIter = affectedVarPairs.begin(); edgeIter != affectedVarPairs.end(); edgeIter++) {
        const pair<int, int>& pairKey = edgeIter->first;
        vector<int>& conditionSet = edgeIter->second;
        int regulatorID = pairKey.first;
        int targetID = pairKey.second;
        double aval = speciesData->getEdgeStatusProb(conditionSet);
        double edgePrior = log(aval);
        double oldEdgePrior = edgePriors[targetID][regulatorID];
        oldStructPrior += oldEdgePrior;
        newStructPrior += edgePrior;
        edgePriors[targetID][regulatorID] = edgePrior;
    }

    priorChange = newStructPrior - oldStructPrior;
}

int MetaLearner::dumpAllGraphs(int currK)
{
    cout << "MetaLearner::dumpAllGraphs" << endl;
    char aFName[1024];
    for (int i = 0; i < speciesDataSet.size(); i++)
    {
        SpeciesDataManager *sdm = speciesDataSet[i];
        const char *dirname = sdm->getOutputLoc();
        sprintf(aFName, "%s/var_mb_pw_k%d.txt", dirname, currK);
        ofstream oFile(aFName);
        PotentialManager *potMgr = sdm->getPotentialManager();
        VariableManager *vMgr = sdm->getVariableManager();
        vector<Variable*>& variableSet = vMgr->getVariableSet();
        for (int j = 0; j < variableSet.size(); j++) {
            Variable *target = variableSet[j];
            SlimFactor *sFactor = sdm->getFactor(target->getID());
            potMgr->dumpVarMB(sFactor, oFile);
        }
        oFile.close();
    }
    return 0;
}

void MetaLearner::showModelParameters()
{
    char aFName[1024];
    for (int i = 0; i < speciesDataSet.size(); i++)
    {
        SpeciesDataManager *sdm = speciesDataSet[i];
        VariableManager *vMgr = sdm->getVariableManager();
        PotentialManager *potMgr = sdm->getPotentialManager();

        const char *dirname = sdm->getOutputLoc();
        sprintf(aFName, "%s/modelparams.txt", dirname);
        ofstream oFile(aFName);

        vector<Variable*>& variableSet = vMgr->getVariableSet();
        for (int j = 0; j < variableSet.size(); j++) {
            Variable *var = variableSet[j];
            SlimFactor *sFactor = sdm->getFactor(var->getID());

            double mbcondvar = 0;
            double mbbias = 0;
            unordered_map<int, double> mbwt;
            potMgr->computePotentialMBCovMean(sFactor, mbcondvar, mbbias, mbwt);

            oFile << "Var=" << var->getName() << "\tWt=-1" << "\tCondVar=" << mbcondvar << "\tCondBias=" << mbbias << "\tCondWt=";

            for (auto dIter = mbwt.begin(); dIter != mbwt.end(); dIter++) {
                if (dIter != mbwt.begin()) {
                    oFile << ",";
                }
                Variable *mbVar = vMgr->getVariable(dIter->first);
                oFile << mbVar->getName() << "=" << dIter->second;
            }
            oFile << endl;
        }

        oFile.close();
    }
}
