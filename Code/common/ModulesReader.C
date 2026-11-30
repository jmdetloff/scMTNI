#include "ModulesReader.H"
#include <fstream>
#include <sstream>
#include <vector>

unordered_map<string, unordered_map<string, int>>
ModulesReader::readModules(string modulesPath)
{
    unordered_map<string, unordered_map<string, int>> modules;

    ifstream file(modulesPath);
    if (!file.is_open()) {
        return modules;
    }

    string line;
    getline(file, line);

    istringstream header(line);

    // Skip gene column when reading in species names
    string name;
    header >> name;

    vector<string> speciesNames;
    while (header >> name) {
        speciesNames.push_back(name);
    }

    while (getline(file, line)) {
        istringstream row(line);

        string gene;
        row >> gene;

        for (auto& species : speciesNames) {
            int moduleID;
            row >> moduleID;

            modules[species][gene] = moduleID;
        }
    }

    return modules;
}