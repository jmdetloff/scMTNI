#include <math.h>
#include <algorithm>
#include "DistanceManager.H"
#include "Matrix.H"
#include "SlimFactor.H"

DistanceManager::DistanceManager()
{
    correlationDistances = nullptr;
	sharedParentDistances = nullptr;
}

Matrix*
DistanceManager::getCorrelationDistances()
{
    return correlationDistances;
}

Matrix*
DistanceManager::getSharedParentDistances()
{
    return sharedParentDistances;
}

void
DistanceManager::initDistances(Matrix& data)
{
    // If distances are already initialized, no need to re-initialize.
	if (correlationDistances != nullptr) {
        return;
    }

	int sampleCount = data.getColCnt();
	int varCount = data.getRowCnt();

	vector<double> ssd(varCount, 0);

	for (int sampleIndex = 0; sampleIndex < sampleCount; sampleIndex++) {
		for (int varIndex = 0; varIndex < varCount; varIndex++) {
			double deviation = data.getValue(varIndex, sampleIndex);
			ssd[varIndex] += deviation * deviation;
		}
	}

	correlationDistances = new Matrix(varCount, varCount);
	correlationDistances->setAllValues(0.0);

	double threshold = sampleCount / 2.0;

	vector<double> invStd(varCount, 0);
	for (int i = 0; i < varCount; i++) {
		invStd[i] = ssd[i] == 0.0 ? 0.0 : 1.0 / sqrt(ssd[i]);
	}

	for (int i = 0; i < varCount; i++) {
		for (int j = i + 1; j < varCount; j++) {
			if (ssd[i] == 0.0 || ssd[j] == 0.0) {
				correlationDistances->setValue(0.5, i, j);
				correlationDistances->setValue(0.5, j, i);
				continue;
			}

			double xy = 0;
			int oppRel = 0;

			for(int k = 0; k < sampleCount; k++) {
				double diff1 = data.getValue(i, k);
				double diff2 = data.getValue(j, k);
				double val = diff1 * diff2;
				xy += val;
				oppRel += (val < 0);
			}

			double cc = abs(xy) * invStd[i] * invStd[j];

			if(oppRel > threshold) {
				cc *= -1;
			}

			cc = 0.5 * (1 - cc);

			correlationDistances->setValue(cc, i, j);
			correlationDistances->setValue(cc, j, i);
		}
	}

	// Initially we have no edges, so no nodes share a parent, and all distances are 1.
	sharedParentDistances = new Matrix(varCount, varCount);
	sharedParentDistances->setAllValues(1);
}

void
DistanceManager::updateSharedParentDistances(const unordered_map<int, SlimFactor*>& factors, int varCount)
{
	vector<double> denoms(varCount, 0);
	for (const auto& entry : factors) {
		if (entry.second == nullptr) {
			continue;
		}
		for (const auto& weight : entry.second->weights) {
			denoms[entry.first] += fabs(weight.second);
		}
	}

	for (auto iter = factors.begin(); iter != factors.end(); ++iter) {
		if (iter->second == nullptr) {
			continue;
		}
		int varID = iter->first;
		const auto& weightsA = iter->second->weights;

		auto other = iter;
		for (++other; other != factors.end(); ++other) {
			if (other->second == nullptr) {
				continue;
			}
			int otherID = other->first;
			const auto& weightsB = other->second->weights;

			auto itA = weightsA.begin();
			auto itB = weightsB.begin();
			double sharedSign = 0;

			while (itA != weightsA.end() && itB != weightsB.end()) {
				if (itA->first == itB->first) {
					double weight1 = itA->second;
					double weight2 = itB->second;
					if ((weight1 >= 0.0) == (weight2 >= 0.0)) {
						sharedSign += (fabs(weight1) + fabs(weight2)) * 0.5;
					}
					++itA;
					++itB;
				} else if (itA->first < itB->first) {
					++itA;
				} else {
					++itB;
				}
			}

			double denom = denoms[varID] + denoms[otherID] - sharedSign;
			double distance = denom == 0.0 ? 1.0 : 1.0 - sharedSign / denom;
			sharedParentDistances->setValue(distance, varID, otherID);
			sharedParentDistances->setValue(distance, otherID, varID);
		}
	}
}
