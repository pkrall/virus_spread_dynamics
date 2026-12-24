#pragma once

#include <mutex>
#include <optional>
#include <string>
#include <map>
//#include <unordered_map>
namespace services
{
    // group (subpopulation) characteristics
    struct TransmissionUnitConfiguration
    {
        enum class KIND { OVERLAY, BLOCK, WEB, UNDEFINED};   // the order of the enumerators defines the order

        // declaration order = comparison order
        KIND   kind = KIND::UNDEFINED;
        int    size = 0;
        int    contact_iterations = 0;
        double turnover_rate = 0.0;
        double transmission_probability = 0.0;

        friend bool operator==(const TransmissionUnitConfiguration&, const TransmissionUnitConfiguration&) = default;
        friend auto operator<=>(const TransmissionUnitConfiguration&, const TransmissionUnitConfiguration&) = default;
    };
    // Configuration  (Meyers-Singleton).
    class Configuration 
    {
    public:
        static Configuration& get_instance();

        // copy and block move
        Configuration(const Configuration&) = delete;
        Configuration& operator=(const Configuration&) = delete;
        Configuration(Configuration&&) = delete;
        Configuration& operator=(Configuration&&) = delete;

        void set(const std::string& key, const std::string& value);
        std::optional<std::string> get(const std::string& key) const;
        std::string get(const std::string& key, const std::string& defaultValue) const;

        // predefined symbols
        // Mathematica
        const std::string MATHEMATICA_LINKNAME = "MATHEMATICA_LINKNAME";
        const std::string MATHEMATICA_INIT_TIMEOUT = "MATHEMATICA_INIT_TIMEOUT";
        // PYTHON
        const std::string PYTHON_EXE = "PYTHON_EXE";
        const std::string PYTHON_SCRIPT_PATH = "PYTHON_SCRIPT_PATH";
        // PostgreSQL
        const std::string PG_HOST = "PG_HOST";
        const std::string PG_PORT = "PG_PORT";
        const std::string PG_DBNAME = "PG_DBNAME";
        const std::string PG_USER = "PG_USER";
        const std::string PG_PASSWORD = "PG_PASSWORD";
        const std::string PG_SSLMODE = "PG_SSLMODE";                  // disable, prefer, require, verify-full ...
        const std::string PG_CONNECT_TIMEOUT = "PG_CONNECT_TIMEOUT";
        // population and transmission group parameters
        int population_width = 0;
        int population_height = 0;
        std::map<TransmissionUnitConfiguration, int> transmission_unit_configurations;
    private:
        Configuration();                     // only getInstance()
        ~Configuration();
        // 
        mutable std::mutex mutex_;           // thread safety
        std::map<std::string, std::string> settings_;
    };
}