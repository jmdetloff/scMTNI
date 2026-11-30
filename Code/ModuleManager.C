#include <algorithm>
#include <iostream>
#include <map>
#include <utility>
#include <vector>
#include "ModuleManager.H"
#include "common/Matrix.H"
#include "common/SlimFactor.H"

void
ModuleManager::setModules(std::unordered_map<int, int> assignments, const std::unordered_map<int, SlimFactor*>& factors)
{
	modules = std::move(assignments);
	clearEdgeCounts();

	for (const auto& entry : factors) {
		if (entry.second == nullptr) {
			continue;
		}
		for (int regID : entry.second->mergedMB) {
			addParent(regID, entry.first);
		}
	}
}

void
ModuleManager::clearEdgeCounts()
{
	moduleInDegree.clear();
	regulatorOutDegree.clear();
}

void
ModuleManager::addParent(int regID, int targetID)
{
	auto module = modules.find(targetID);
	if (module != modules.end()) {
		++moduleInDegree[module->second][regID];
	}
	++regulatorOutDegree[regID];
}

double
ModuleManager::getModuleContrib(int regID, int targetID, double weight) const
{
	auto assignment = modules.find(targetID);
	if (assignment == modules.end()) {
		return 0;
	}

	auto module = moduleInDegree.find(assignment->second);
	if (module == moduleInDegree.end()) {
		return 0;
	}

	auto inDegree = module->second.find(regID);
	if (inDegree == module->second.end()) {
		return 0;
	}

	return weight * (static_cast<double>(inDegree->second) / regulatorOutDegree.at(regID));
}

void
ModuleManager::rebuildModules(const Matrix& correlationDistances, const Matrix& sharedParentDistances, const std::unordered_map<int, SlimFactor*>& factors)
{
	auto groupMembers = [](const auto& assignments) {
		std::map<int, std::vector<int>> membersByModule;
		for (const auto& assignment : assignments) {
			membersByModule[assignment.second].push_back(assignment.first);
		}
		for (auto& module : membersByModule) {
			std::sort(module.second.begin(), module.second.end());
		}
		return membersByModule;
	};

	auto geneDistance = [&](int first, int second) {
		return (correlationDistances.getValue(first, second)
		        + sharedParentDistances.getValue(first, second)) / 2.0;
	};

	auto averageDistance = [&](int gene, const std::vector<int>& members) {
		double sum = 0.0;
		int count = 0;
		for (int member : members) {
			if (member == gene) {
				continue;
			}
			sum += geneDistance(gene, member);
			++count;
		}
		return sum / count;
	};

	auto meanWithinModuleDistance = [&](const auto& assignments) {
		double sum = 0.0;
		std::size_t pairCount = 0;
		for (const auto& module : groupMembers(assignments)) {
			const auto& members = module.second;
			for (std::size_t i = 0; i < members.size(); ++i) {
				for (std::size_t j = i + 1; j < members.size(); ++j) {
					sum += geneDistance(members[i], members[j]);
					++pairCount;
				}
			}
		}
		return pairCount == 0 ? 0.0 : sum / pairCount;
	};

	const int maxRounds = 1;
	std::vector<std::unordered_map<int, int>> history{modules};
	auto assignments = modules;
	std::vector<int> genes;
	genes.reserve(assignments.size());
	for (const auto& assignment : assignments) {
		genes.push_back(assignment.first);
	}
	std::sort(genes.begin(), genes.end());

	auto membersByModule = groupMembers(assignments);
	for (int round = 1; round <= maxRounds; ++round) {
		int moved = 0;
		for (int gene : genes) {
			int& assignment = assignments.at(gene);
			int currentModule = assignment;
			auto& currentMembers = membersByModule.at(currentModule);
			if (currentMembers.size() == 1) {
				continue;
			}

			double bestDistance = averageDistance(gene, currentMembers);
			for (const auto& module : membersByModule) {
				if (module.first == currentModule) {
					continue;
				}
				double distance = averageDistance(gene, module.second);
				if (distance < bestDistance) {
					bestDistance = distance;
					assignment = module.first;
				}
			}
			if (assignment != currentModule) {
				auto& destinationMembers = membersByModule.at(assignment);
				currentMembers.erase(std::lower_bound(currentMembers.begin(), currentMembers.end(), gene));
				destinationMembers.insert(
					std::lower_bound(destinationMembers.begin(), destinationMembers.end(), gene), gene);
				++moved;
			}
		}

		std::cout << "MODULE REFINEMENT ROUND " << round << " movedGenes=" << moved << std::endl;
		if (moved == 0) {
			break;
		}

		auto cycleStart = std::find(history.begin(), history.end(), assignments);
		if (cycleStart != history.end()) {
			auto best = cycleStart;
			double bestDistance = meanWithinModuleDistance(*best);
			for (auto state = cycleStart + 1; state != history.end(); ++state) {
				double distance = meanWithinModuleDistance(*state);
				if (distance < bestDistance) {
					bestDistance = distance;
					best = state;
				}
			}
			assignments = *best;
			std::cout << "MODULE REFINEMENT detected a cycle of " << history.end() - cycleStart
			          << " rounds; keeping the assignment with the lowest mean within-module distance"
			          << std::endl;
			break;
		}
		history.push_back(assignments);
	}

	setModules(std::move(assignments), factors);
}
