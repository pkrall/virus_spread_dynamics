#pragma once

#include "Dialog.h"
// run the simulation with dialog-defined parameters
class SimulationDialog : public Dialog {
public:
    SimulationDialog();

protected:
    BOOL onInitDialog() override;
    BOOL onCommand(int id, int notifyCode, HWND control) override;
};


// start the simulation with boot parameters
class StartDialog : public Dialog {
public:
    StartDialog();

protected:
    BOOL onInitDialog() override;
    BOOL onCommand(int id, int notifyCode, HWND control) override;

};




