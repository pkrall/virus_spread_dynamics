#pragma once
#include <string>
#include <chrono>
#include <memory>
#include <optional>
#include <pqxx/pqxx> // ignore the clangd message, the build is ok

#include <string>

namespace services { class Configuration; }

namespace persistence
{

    // Connection parameters for PostgreSQL, read from the Configuration.
    struct DbSettings {
        std::string host;
        std::string port;
        std::string dbname;
        std::string user;
        std::string password;
        std::string sslmode;
        std::string connectTimeoutSec;

        static DbSettings fromConfiguration(const services::Configuration& cfg);

        // libpq connection string ("host='...' port='...' ..."), values quoted and escaped
        std::string toConnectionString() const;

        // Same as toConnectionString(), but without the password (for logging)
        std::string toLogString() const;
    };
    // Owns exactly one PostgreSQL connection (RAII):
    // the constructor opens it, the destructor closes it.
    // Not thread-safe: use one DbConnection per thread (or a pool).
    class DbConnection {
    public:
        // Throws pqxx::broken_connection if the connection cannot be established.
        explicit DbConnection(const DbSettings& settings);
        ~DbConnection();

        DbConnection(const DbConnection&) = delete;
        DbConnection& operator=(const DbConnection&) = delete;
        DbConnection(DbConnection&&) noexcept;
        DbConnection& operator=(DbConnection&&) noexcept;

        std::optional<std::chrono::system_clock::time_point> start_time;
        bool is_open() const;

        // Runs a query that returns exactly one row with one column and converts the value to T.
        // Throws pqxx::sql_error on SQL errors, pqxx::usage_error if the result is not exactly 1x1.
        template <typename T>
        T queryValue(const std::string& sql) {
            pqxx::nontransaction tx(*conn_);
            return tx.query_value<T>(sql);
        }

        // Access to the underlying connection, e.g. for transactions (pqxx::work).
        pqxx::connection& native();

    private:
        std::unique_ptr<pqxx::connection> conn_;
    };

} // namespace persistence
