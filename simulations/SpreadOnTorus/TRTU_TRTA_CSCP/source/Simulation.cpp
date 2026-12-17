#include "Simulation.h"

#include <conio.h>

#include "Services/Mathematica/MathematicaProxy.h"
#include "Services/Python/PythonProxy.h"
#include "Services/Configuration.h"

Simulation& Simulation::getInstance() {
    // A function-local static is initialised exactly once, thread-safe (C++11).
    // Defining it in this .cpp file guarantees a single instance even across
    // shared-library boundaries.
    static Simulation instance;
    return instance;
}

Simulation::Simulation() = default;

// The instance is destroyed at program exit, after main() has returned.
// Do not access other static objects (e.g. loggers) here, they may already be gone.
Simulation::~Simulation() = default;

bool Simulation::initialize(const char* db_user, const char* db_pwd, int* integer_to_factor) {
    if (initialized) { return true; }
    // verify mathematica is there
    services::MathematicaStatus mathematica_status = services::MathematicaStatus::OK;
    if ((mathematica_status = services::MathematicaProxy::init()) == services::MathematicaStatus::OK
        && (mathematica_status = services::MathematicaProxy::instance()->test_mathematica(integer_to_factor)) == services::MathematicaStatus::OK, integer_to_factor) {
        printf("mathematica works \n");
    } else {
        printf("mathematica integration fails, status=%s", mathematica_status.identify());
        char c = _getch();
        exit(-1);
    }

    // verify python is there
    if (!services::PythonProxy::getInstance()->test_python_integration(2, 3)) {
        printf("python integration fails, message = %s", services::PythonProxy::getInstance()->lastMessage());
        char c = _getch();
        exit(-1);
    }
    else {
        printf("python integration ok, message = %s", services::PythonProxy::getInstance()->lastMessage().c_str());
    }
    // verify db connection
    try {
        db_connection.reset(new persistence::DbConnection(persistence::DbSettings::fromConfiguration(services::Configuration::get_instance())));
        if (db_connection->is_open()) {
            printf("connected to db");
            initialized = true;
        }
        else {
            printf("could not connect to db"); 
            char c = _getch();
            exit(-1);
        }
    }
    catch (...) {
        printf("attempt to connect to db caused exception");
        db_connection.reset(nullptr);
        char c = _getch();
        exit(-1);
    }
    
    return true;
}
