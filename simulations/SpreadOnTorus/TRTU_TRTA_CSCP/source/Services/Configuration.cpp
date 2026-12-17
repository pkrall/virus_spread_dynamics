#include "Configuration.h"
namespace services {
    Configuration& Configuration::get_instance() {

        static Configuration instance;
        return instance;
    }

    Configuration::Configuration()
    {
        // by now, values for symbols are hardcoded
        set(MATHEMATICA_LINKNAME, "MathKernel.exe");
        set(MATHEMATICA_INIT_TIMEOUT,"5000");
        set(PYTHON_EXE,"py");
        set(PYTHON_SCRIPT_PATH, "C:/ScientificWork/TRTU_TRTA_CSCP/simulations/SpreadOnTorus/TRTU_TRTA_CSCP/source/Services/Python");
        set(PG_HOST, "localhost");
        set(PG_PORT, "5432");
        set(PG_DBNAME, "Torus");
        set(PG_USER, "USR");
        set(PG_PASSWORD, "PWD");  // we don't overdo security by now
        set(PG_SSLMODE, "prefer");
        set(PG_CONNECT_TIMEOUT, "5000");
    }
    Configuration::~Configuration() = default;

    void Configuration::set(const std::string& key, const std::string& value) {
        std::lock_guard<std::mutex> lock(mutex_);
        settings_[key] = value;
    }

    std::optional<std::string> Configuration::get(const std::string& key) const {
        std::lock_guard<std::mutex> lock(mutex_);
        auto it = settings_.find(key);
        if (it == settings_.end()) return std::nullopt;
        return it->second;
    }

    std::string Configuration::get(const std::string& key, const std::string& defaultValue) const {
        return get(key).value_or(defaultValue);
    }
}