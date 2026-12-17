#include "SimulationDialog.h"
#include "Resource.h"
#include "../../source/Simulation.h"

SimulationDialog::SimulationDialog()
    : Dialog(IDD_SIMULATION_DIALOG)
{
}

 
BOOL SimulationDialog::onInitDialog()
{
    return TRUE;
}

BOOL SimulationDialog::onCommand(int id, int notifyCode, HWND control)
{

    // IDCANCEL: let the base class close the dialog.
    return Dialog::onCommand(id, notifyCode, control);
}
/////////////////////////////////////////////
StartDialog::StartDialog()
    : Dialog(IDD_START_DIALOG) {}

BOOL StartDialog::onInitDialog()
{
    return TRUE;
}

BOOL StartDialog::onCommand(int id, int notifyCode, HWND control)
{
    switch (id)
    {
    case IDC_START:
        int integer_to_factor = 19601022;
        if (Simulation::getInstance().initialize(nullptr, nullptr, &integer_to_factor)) {
            SimulationDialog simulation_dialog;
            simulation_dialog.showModal(GetModuleHandleW(nullptr), hwnd());
        }
    }
    // IDCANCEL: let the base class close the dialog.
    return Dialog::onCommand(id, notifyCode, control);
}

