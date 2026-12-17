// TRTU_TRTA_CSCP_vs.cpp : Defines the entry point for the application.
//

#include "framework.h"
#include "TRTU_TRTA_CSCP_vs.h"
#include "SimulationDialog.h"
#include <iostream>
#include <conio.h>
#include "../../source/Simulation.h"

#define MAX_LOADSTRING 100

// Global Variables:
HINSTANCE hInst;                                // current instance
WCHAR szTitle[MAX_LOADSTRING];                  // The title bar text
WCHAR szWindowClass[MAX_LOADSTRING];            // the main window class name

// Forward declarations of functions included in this code module:
LRESULT CALLBACK    WndProc(HWND, UINT, WPARAM, LPARAM);
INT_PTR CALLBACK    About(HWND, UINT, WPARAM, LPARAM);
// open console for some user interaction and check environment
void OpenConsole()
{
    // open console
    if (!AttachConsole(ATTACH_PARENT_PROCESS))
        AllocConsole();

    FILE* f;
    freopen_s(&f, "CONOUT$", "w", stdout);
    freopen_s(&f, "CONOUT$", "w", stderr);
    freopen_s(&f, "CONIN$", "r", stdin);

    std::ios::sync_with_stdio(true);
    std::cout.clear(); std::cerr.clear(); std::cin.clear();
    std::wcout.clear(); std::wcerr.clear(); std::wcin.clear();
    
}

//
int APIENTRY wWinMain(_In_ HINSTANCE hInstance,
    _In_opt_ HINSTANCE hPrevInstance,
    _In_ LPWSTR    lpCmdLine,
    _In_ int       nCmdShow)
{
    UNREFERENCED_PARAMETER(hPrevInstance);
    UNREFERENCED_PARAMETER(lpCmdLine);
    OpenConsole();

    // The dialog is the whole application: no main window, no message loop needed
    StartDialog dlg;
    INT_PTR result = dlg.showModal(hInstance, nullptr);

    if (result == -1)
        std::cerr << "Dialog could not be created, error " << GetLastError() << std::endl;
    else if (result == IDOK)
        std::cout << "created dialog" << std::endl;

    return 0;
}