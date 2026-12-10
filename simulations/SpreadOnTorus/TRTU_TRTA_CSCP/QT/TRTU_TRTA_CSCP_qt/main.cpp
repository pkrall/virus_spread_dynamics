#include "mainwindow.h"

#include <QApplication>
#include "../../source/Services/Mathematica/MathematicaProxy.h"
#ifdef _WIN32
    #ifndef NOMINMAX
        #define NOMINMAX
    #endif
    #ifndef WIN32_LEAN_AND_MEAN
        #define WIN32_LEAN_AND_MEAN
    #endif
    #include <windows.h>
#endif
#include <cstdio>
#include <iostream>
#include <conio.h>

void OpenConsole()
{
#ifdef _WIN32
    FreeConsole();
    AllocConsole();

    FILE* f;
    freopen_s(&f, "CONOUT$", "w", stdout);
    freopen_s(&f, "CONOUT$", "w", stderr);
    freopen_s(&f, "CONIN$", "r", stdin);

    std::ios::sync_with_stdio(true);
    std::cout.clear(); std::cerr.clear(); std::cin.clear();
    std::wcout.clear(); std::wcerr.clear(); std::wcin.clear();
#else
    #error "Not implemented: need to check what to do here"
#endif
}
int main(int argc, char *argv[])
{
    OpenConsole();
    // first check whether we have required services
    services::MathematicaStatus mathematica_status = services::MathematicaStatus::OK;
    if ((mathematica_status = services::MathematicaProxy::init()) != services::MathematicaStatus::OK
        || (mathematica_status = services::MathematicaProxy::instance()->test_mathematica(nullptr)) != services::MathematicaStatus::OK) {
        printf("failed to and test start mathematica, status=%s", mathematica_status.identify());
        char c = _getch();
        exit(c);
    }
    QApplication a(argc, argv);
    MainWindow w;
    w.show();
    return QApplication::exec();
}
