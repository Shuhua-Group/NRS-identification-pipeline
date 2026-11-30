//
//  config.h
//  human_pangenome
//
//  Created by kongshuang on 03/07/2022.
//

#ifndef config_h
#define config_h

#include <unistd.h>
#include <unordered_map>
#include <fstream>

#include "logger.h"
#include "utils.h"

namespace
{
    std::string trimString(const std::string& str)
    {
        const auto first = str.find_first_not_of(" \t\r\n");
        if (first == std::string::npos) return {};
        return str.substr(first, str.find_last_not_of(" \t\r\n") - first + 1);
    }
}

class Config
{
public:
    static Config& instance()
    {
        static Config cfg;
        return cfg;
    }

    static void load(const std::string& filename)
    {
        std::ifstream fin(filename);
        if (!fin) throw std::runtime_error("Can't open config file: " + filename);

        std::string dirname = "";
        size_t slash = filename.find_last_of("/");
        if (slash != std::string::npos)
        {
            dirname = filename.substr(0, slash + 1);
        }

        std::string buffer;
        Logger::get().debug() << "Loading " << filename;
        while (std::getline(fin, buffer))
        {
            buffer = trimString(buffer);
            if (buffer.empty() || buffer.front() == '#') continue;

            if (buffer.rfind("%include", 0) == 0)
            {
                const auto include = trimString(buffer.substr(8));
                if (include.empty()) throw std::runtime_error("Missing include path in " + filename);
                Config::load((fs::path(dirname) / include).string());
                continue;
            }

            const auto separator = buffer.find('=');
            if (separator == std::string::npos)
            {
                throw std::runtime_error("Expected key = value in " + filename);
            }
            std::string key = trimString(buffer.substr(0, separator));
            std::string value = trimString(buffer.substr(separator + 1));
            //Config::instance()._parameters[key] = std::atof(value.c_str());
            Config::instance()._parameters[key] = value ;
            Logger::get().debug() << "\t" << key << "=" << value;
        }
    }

    static std::string get(const std::string& key)
    {
        auto itVal = Config::instance()._parameters.find(key);
        if (itVal == Config::instance()._parameters.end())
        {
            throw std::runtime_error("No such parameter: " + key);
        }
        return itVal->second;
    }

    static std::string getOr(const std::string& key, const std::string& fallback)
    {
        const auto& params = instance()._parameters;
        const auto found = params.find(key);
        return found == params.end() ? fallback : found->second;
    }

    static const std::string& referenceFasta()
    {
        const auto& params = instance()._parameters;
        const auto current = params.find("ReferenceFasta");
        const auto legacy = params.find("Grch38Noalt");
        const bool hasCurrent = current != params.end() && !current->second.empty();
        const bool hasLegacy = legacy != params.end() && !legacy->second.empty();
        if (hasCurrent && hasLegacy && current->second != legacy->second)
            throw std::runtime_error("ReferenceFasta and Grch38Noalt specify different FASTA paths");
        if (hasCurrent) return current->second;
        if (hasLegacy) return legacy->second;
        throw std::runtime_error("Set ReferenceFasta to the path of the reference FASTA");
    }

    static void addParameters(const std::string& paramsString)
    {
        Logger::get().debug() << "Extrta parameters:";
        auto params = splitString(paramsString, ',');
        for (auto param : params)
        {
            auto keyVal = splitString(param, '=');
            std::string key = trimString(keyVal[0]);
            std::string value = trimString(keyVal[1]);
            Config::instance()._parameters[key] = value;
            Logger::get().debug() << "\t" << key << "=" << value;
        }
    }

private:
    Config(){}
    //std::unordered_map<std::string, float> _parameters;
    std::unordered_map<std::string, std::string> _parameters;
};

/*
struct Parameters
{
    static Parameters& get()
    {
        static Parameters param;
        return param;
    }

    int     minimumOverlap;
    size_t     kmerSize;
    size_t     numThreads;
    bool     unevenCoverage;
    bool    shortSequences;
}; */
#endif /* config_h */
