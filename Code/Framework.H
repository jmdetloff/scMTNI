/*The class which brings it all together*/
#ifndef _FRAMEWORK
#define _FRAMEWORK

class MetaLearner;
class SpeciesDistance;

class Framework
{
	public:
		Error::ErrorCode init(int, char**);
		int start();

	private:
		MetaLearner metaLearner;
		SpeciesDistance spData;
};
#endif
