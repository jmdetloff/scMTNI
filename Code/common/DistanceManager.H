#ifndef _DISTANCE_MANAGER
#define _DISTANCE_MANAGER

#include <unordered_map>
#include <unordered_set>

using namespace std;

class Matrix;
class SlimFactor;

class DistanceManager
{
    public:
        DistanceManager();

        Matrix* getCorrelationDistances();

        Matrix* getSharedParentDistances();

        void initDistances(Matrix& data);

        void updateSharedParentDistances(const unordered_map<int, SlimFactor*>& factors, int varCount);

    private:
        // Used for defining modules, the distance metric based on expression.
		Matrix* correlationDistances;

		// Used for defining modules, the distance metric based on shared parents.
		Matrix* sharedParentDistances;
};

#endif
