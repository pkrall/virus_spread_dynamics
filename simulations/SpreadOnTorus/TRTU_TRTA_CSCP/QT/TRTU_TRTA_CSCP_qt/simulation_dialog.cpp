#include "simulation_dialog.h"
#include "./ui_simulation_dialog.h"

SimulationDialog::SimulationDialog(QWidget *parent)
    : QDialog(parent)
    , ui(new Ui::Dialog)
{
    ui->setupUi(this);
}

SimulationDialog::~SimulationDialog()
{
    delete ui;
}