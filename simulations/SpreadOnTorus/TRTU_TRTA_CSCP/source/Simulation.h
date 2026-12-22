#pragma once

#include <mutex>

#include "services/Persistence/DB.h"

// The environment - independent core program whic can be started from different GUIs
// Simulation as a singleton (Meyers singleton). Access exclusively via Simulation::getInstance().

class Simulation 
{
public:
    // Returns the single instance; it is created on first use (thread-safe since C++11).
    static Simulation& getInstance();

    // Prevent copying and moving so that no second instance can be created.
    Simulation(const Simulation&) = delete;
    Simulation& operator=(const Simulation&) = delete;
    Simulation(Simulation&&) = delete;
    Simulation& operator=(Simulation&&) = delete;

    // the public interface of the simulation. 
    // initialize, start mathematica, python server,connect to fb
    bool initialize(const char* db_user, const char* db_pwd, int*);
private:
    Simulation();                // only getInstance() may construct
    ~Simulation();

    mutable std::mutex mutex_;   // protects the simulation state when accessed from several threads
    bool initialized = false;
    std::unique_ptr<persistence::DbConnection> db_connection;
    // TODO: add the simulation state here.
};

