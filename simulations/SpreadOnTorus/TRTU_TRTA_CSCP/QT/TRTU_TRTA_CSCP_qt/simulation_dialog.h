#ifndef SIMULATION_DIALOG_H
#define SIMULATION_DIALOG_H
#pragma once
#include <QDialog>

namespace Ui {
class Dialog;
}

class SimulationDialog : public QDialog
{
    Q_OBJECT

public:
    explicit SimulationDialog(QWidget *parent = nullptr);
    ~SimulationDialog() override;

    Ui::Dialog *ui;
};
#endif