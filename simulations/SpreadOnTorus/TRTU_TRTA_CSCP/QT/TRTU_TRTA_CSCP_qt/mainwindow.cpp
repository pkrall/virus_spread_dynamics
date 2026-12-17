#include "mainwindow.h"
#include "./ui_mainwindow.h"
#include "simulation_dialog.h"
#include "../../source/Simulation.h"

MainWindow::MainWindow(QWidget *parent)
    : QMainWindow(parent)
    , ui(new Ui::MainWindow)
{
    ui->setupUi(this);
    connect(ui->pbCancel, &QPushButton::clicked, this, &MainWindow::onPbCancelClicked);
    connect(ui->pbStart, &QPushButton::clicked, this, &MainWindow::onPbStartClicked);
}

MainWindow::~MainWindow()
{
    delete ui;
}

void MainWindow::onPbStartClicked()
{
    int integer_to_factor = 19601022;
    if (Simulation::getInstance().initialize(nullptr, nullptr, &integer_to_factor)) {
        SimulationDialog simulation_dialog(this);
        simulation_dialog.exec();
    }
}


void MainWindow::onPbCancelClicked()
{
    close();
}

