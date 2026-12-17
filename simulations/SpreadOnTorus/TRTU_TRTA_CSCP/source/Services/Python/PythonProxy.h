#pragma once

#include <mutex>
#include <string>
#include <vector>
#include <memory>
#ifdef _WIN32

typedef void* HANDLE;
#else
#include <sys/types.h>
#endif

namespace services
{
    // Proxy for permanent Python-process (python_server.py).
    //
    class PythonProxy
    {
    public:
        // pythonExe: Python interpreter
        // scriptDir: location of python scripts
        
        ~PythonProxy();
        static PythonProxy* getInstance();
        PythonProxy(const PythonProxy&) = delete;
        PythonProxy& operator=(const PythonProxy&) = delete;

        bool start();            // starts
        void stop();             // finish
        bool isRunning() const;

        // draw a rectangle and return product of dimensions
        bool test_python_integration(int x, int y);

        // last message
        const std::string& lastMessage() const { return m_lastMessage; }

    private:
        PythonProxy();
        static std::unique_ptr<PythonProxy> instance;
        // executes a command, returns 'true' in case of success.
        bool call(const std::vector<std::string>& request, std::string& result);

        bool writeLine(const std::string& line);
        bool readLine(std::string& line);
        void closeHandles();

        std::string m_pythonExe;
        std::string m_scriptDir;
        std::string m_lastMessage;
        std::string m_readBuffer;
        std::mutex  m_mutex;     // ein Befehl zur Zeit
        bool        m_running = false;

#ifdef _WIN32
        HANDLE m_process = nullptr;
        HANDLE m_toChild = nullptr;   // stdin of child
        HANDLE m_fromChild = nullptr;  // stdin of child
#else
        pid_t m_pid = -1;
        int   m_toChild = -1;
        int   m_fromChild = -1;
#endif
    };
}
