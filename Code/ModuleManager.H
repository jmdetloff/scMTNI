#ifndef _MODULE_MANAGER_
#define _MODULE_MANAGER_

#include <unordered_map>

class Matrix;
class SlimFactor;

class ModuleManager
{
	public:
		void setModules(std::unordered_map<int, int> assignments, const std::unordered_map<int, SlimFactor*>& factors);
		void addParent(int regID, int targetID);
		void clearEdgeCounts();
		double getModuleContrib(int regID, int targetID, double weight) const;
		void rebuildModules(const Matrix& correlationDistances, const Matrix& sharedParentDistances, const std::unordered_map<int, SlimFactor*>& factors);

	private:
		std::unordered_map<int, int> modules;
		std::unordered_map<int, std::unordered_map<int, int>> moduleInDegree;
		std::unordered_map<int, int> regulatorOutDegree;
};

#endif
