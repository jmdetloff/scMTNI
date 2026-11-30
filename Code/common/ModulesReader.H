#ifndef _MODULES_READER
#define _MODULES_READER

#include <unordered_map>
#include <string>

using namespace std;

namespace ModulesReader {
    unordered_map<string, unordered_map<string, int>> readModules(string modulesPath);
}

#endif