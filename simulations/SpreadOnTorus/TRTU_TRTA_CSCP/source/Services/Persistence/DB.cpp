
#include "../Configuration.h"
#include "DB.h"

namespace persistence
{
    namespace {

        // libpq rules: enclose value in single quotes, escape ' and \ with a backslash
        std::string quote(const std::string& value) {
            std::string out = "'";
            for (char c : value) {
                if (c == '\'' || c == '\\')
                    out += '\\';
                out += c;
            }
            out += '\'';
            return out;
        }

        void append(std::string& conn, const char* key, const std::string& value) {
            if (value.empty())
                return;                      // let libpq use its default
            if (!conn.empty())
                conn += ' ';
            conn += key;
            conn += '=';
            conn += quote(value);
        }
    } // namespace

    DbSettings DbSettings::fromConfiguration(const services::Configuration& cfg) {
        DbSettings s;
        s.host = cfg.get(cfg.PG_HOST, "localhost");
        s.port = cfg.get(cfg.PG_PORT, "5432");
        s.dbname = cfg.get(cfg.PG_DBNAME, "");
        s.user = cfg.get(cfg.PG_USER, "");
        s.password = cfg.get(cfg.PG_PASSWORD, "");
        s.sslmode = cfg.get(cfg.PG_SSLMODE, "prefer");
        s.connectTimeoutSec = cfg.get(cfg.PG_CONNECT_TIMEOUT, "5");
        return s;
    }

    std::string DbSettings::toConnectionString() const {
        std::string conn = toLogString();
        append(conn, "password", password);
        return conn;
    }

    std::string DbSettings::toLogString() const {
        std::string conn;
        append(conn, "host", host);
        append(conn, "port", port);
        append(conn, "dbname", dbname);
        append(conn, "user", user);
        append(conn, "sslmode", sslmode);
        append(conn, "connect_timeout", connectTimeoutSec);
        return conn;
    }
    DbConnection::DbConnection(const DbSettings& settings)
        : conn_(std::make_unique<pqxx::connection>(settings.toConnectionString())) {
        start_time = std::chrono::system_clock::now();
    }

    DbConnection::~DbConnection() = default;   // pqxx::connection closes itself

    DbConnection::DbConnection(DbConnection&&) noexcept = default;
    DbConnection& DbConnection::operator=(DbConnection&&) noexcept = default;

    bool DbConnection::is_open() const {
        return conn_ && conn_->is_open();
    }

    pqxx::connection& DbConnection::native() {
        return *conn_;
    }
}