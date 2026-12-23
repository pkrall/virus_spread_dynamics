cmake_minimum_required(VERSION 3.16)
project(TRTU_TRTA_CSCP_qt VERSION 0.1 LANGUAGES CXX)

set(CMAKE_AUTOUIC ON)
set(CMAKE_AUTOMOC ON)
set(CMAKE_AUTORCC ON)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(QT NAMES Qt6 Qt5 REQUIRED COMPONENTS Widgets)
find_package(Qt${QT_VERSION_MAJOR} REQUIRED COMPONENTS Widgets)
find_package(libpqxx CONFIG REQUIRED)

set(PROJECT_SOURCES
    main.cpp
    mainwindow.cpp
    mainwindow.h
    mainwindow.ui
    ../../source/Services/Mathematica/MathematicaProxy.h ../../source/Services/Mathematica/MathematicaProxy.cpp
    ../../source/Services/Configuration.h ../../source/Services/Configuration.cpp
    ../../source/Services/Python/python_server.py ../../source/Services/Python/PythonProxy.cpp ../../source/Services/Python/PythonProxy.h
    ../../source/Services/Configuration.cpp ../../source/Services/Configuration.h
    ../../source/Services/Persistence/DB.cpp ../../source/Services/Persistence/DB.h
    ../../source/Simulation.cpp ../../source/Simulation.h
    .clangd
    simulation_dialog.ui
    simulation_dialog.h simulation_dialog.cpp
    ../../source/model/Cell.cpp ../../source/model/Cell.h ../../source/model/Strain.cpp ../../source/model/Strain.h
    ../../source/model/CellSet.cpp ../../source/model/CellSet.h
    ../../source/services/Auxiliary.cpp ../../source/services/Auxiliary.h
    ../../source/model/CellStatePropagation.cpp ../../source/model/CellStatePropagation.h
    ../../source/model/Population.cpp ../../source/model/Population.h
)

if(${QT_VERSION_MAJOR} GREATER_EQUAL 6)
    qt_add_executable(TRTU_TRTA_CSCP_qt
        MANUAL_FINALIZATION
            ${PROJECT_SOURCES}
    )
    # Define target properties for Android with Qt 6 as:
    #    set_property(TARGET TRTU_TRTA_CSCP_qt APPEND PROPERTY QT_ANDROID_PACKAGE_SOURCE_DIR
    #                 ${CMAKE_CURRENT_SOURCE_DIR}/android)
    # For more information, see https://doc.qt.io/qt-6/qt-add-executable.html#target-creation
else()
    if(ANDROID)
        add_library(TRTU_TRTA_CSCP_qt SHARED
            ${PROJECT_SOURCES}
        )
        # Define properties for Android with Qt 5 after find_package() calls as:
        #    set(ANDROID_PACKAGE_SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/android")
    else()
        add_executable(TRTU_TRTA_CSCP_qt
            ${PROJECT_SOURCES}
        )
    endif()
endif()

# Wolfram WSTP (Mathematica-Anbindung)
set(WSTP_DIR "C:/Program Files/Wolfram Research/Wolfram Engine/15.0/SystemFiles/Links/WSTP/DeveloperKit/Windows-x86-64/CompilerAdditions")

target_include_directories(TRTU_TRTA_CSCP_qt PRIVATE ${WSTP_DIR})
target_link_directories(TRTU_TRTA_CSCP_qt PRIVATE ${WSTP_DIR})

target_link_libraries(TRTU_TRTA_CSCP_qt PRIVATE
    Qt${QT_VERSION_MAJOR}::Widgets
    wstp64i4.lib
    libpqxx::pqxx
)

# Qt for iOS sets MACOSX_BUNDLE_GUI_IDENTIFIER automatically since Qt 6.1.
# If you are developing for iOS or macOS you should consider setting an
# explicit, fixed bundle identifier manually though.
if(${QT_VERSION} VERSION_LESS 6.1.0)
    set(BUNDLE_ID_OPTION MACOSX_BUNDLE_GUI_IDENTIFIER com.example.TRTU_TRTA_CSCP_qt)
endif()
set_target_properties(TRTU_TRTA_CSCP_qt PROPERTIES
    ${BUNDLE_ID_OPTION}
    MACOSX_BUNDLE_BUNDLE_VERSION ${PROJECT_VERSION}
    MACOSX_BUNDLE_SHORT_VERSION_STRING ${PROJECT_VERSION_MAJOR}.${PROJECT_VERSION_MINOR}
    MACOSX_BUNDLE TRUE
    WIN32_EXECUTABLE FALSE
)

include(GNUInstallDirs)
install(TARGETS TRTU_TRTA_CSCP_qt
    BUNDLE DESTINATION .
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)

if(QT_VERSION_MAJOR EQUAL 6)
    qt_finalize_executable(TRTU_TRTA_CSCP_qt)
endif()
