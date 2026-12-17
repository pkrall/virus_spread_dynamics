#include "PythonProxy.h"

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#else
#include <csignal>
#include <sys/wait.h>
#include <unistd.h>
#endif

#include <cstring>
#include "../Configuration.h"

namespace services
{
    std::unique_ptr<PythonProxy> PythonProxy::instance(new PythonProxy());
    PythonProxy* PythonProxy::getInstance() { return instance.get(); }
    std::string unescape(const std::string& s)
    {
        std::string out;
        for (size_t i = 0; i < s.size(); ++i)
        {
            if (s[i] == '\\' && i + 1 < s.size())
            {
                char c = s[++i];
                out += (c == 'n') ? '\n' : (c == 't') ? '\t' : c;
            }
            else
                out += s[i];
        }
        return out;
    }


    PythonProxy::PythonProxy()
        : m_pythonExe(Configuration::get_instance().get(Configuration::get_instance().PYTHON_EXE, ""))
        , m_scriptDir(Configuration::get_instance().get(Configuration::get_instance().PYTHON_SCRIPT_PATH,""))
    {}

    PythonProxy::~PythonProxy()
    {
        stop();
    }

    bool PythonProxy::isRunning() const
    {
        return m_running;
    }

    // ---------------------------------------------------------------------------
    // Prozess starten / beenden
    // ---------------------------------------------------------------------------
#ifdef _WIN32

    bool PythonProxy::start()
    {
        if (m_running)
            return true;
        SetEnvironmentVariableA("PYTHONHOME", NULL); // in Qt debugging can fail otherwise
        SetEnvironmentVariableA("PYTHONPATH", NULL); // in Qt debugging can fail otherwise
        //
        SECURITY_ATTRIBUTES sa{ sizeof(sa), nullptr, TRUE };
        HANDLE childStdinRead = nullptr, childStdoutWrite = nullptr;

        if (!CreatePipe(&childStdinRead, &m_toChild, &sa, 0) ||
            !CreatePipe(&m_fromChild, &childStdoutWrite, &sa, 0))
        {
            m_lastMessage = "CreatePipe failed";
            closeHandles();
            return false;
        }
        SetHandleInformation(m_toChild, HANDLE_FLAG_INHERIT, 0);
        SetHandleInformation(m_fromChild, HANDLE_FLAG_INHERIT, 0);

        // stderr 
        HANDLE childStderr = nullptr;
        HANDLE ourStderr = GetStdHandle(STD_ERROR_HANDLE);
        if (ourStderr && ourStderr != INVALID_HANDLE_VALUE)
            DuplicateHandle(GetCurrentProcess(), ourStderr, GetCurrentProcess(),
                &childStderr, 0, TRUE, DUPLICATE_SAME_ACCESS);

        STARTUPINFOA si{};
        si.cb = sizeof(si);
        si.dwFlags = STARTF_USESTDHANDLES;
        si.hStdInput = childStdinRead;
        si.hStdOutput = childStdoutWrite;
        si.hStdError = childStderr;

        std::string cmdLine = "\"" + m_pythonExe + "\" -u \"" + m_scriptDir + "/python_server.py\"";
        PROCESS_INFORMATION pi{};
        BOOL ok = CreateProcessA(nullptr, &cmdLine[0], nullptr, nullptr, TRUE,
            CREATE_NO_WINDOW, nullptr, nullptr, &si, &pi);


        CloseHandle(childStdinRead);
        CloseHandle(childStdoutWrite);
        if (childStderr)
            CloseHandle(childStderr);

        if (!ok)
        {
            m_lastMessage = "Python could not be started (" + m_pythonExe
                + "), error " + std::to_string(GetLastError());
            closeHandles();
            return false;
        }
        CloseHandle(pi.hThread);
        m_process = pi.hProcess;
        m_running = true;
        m_readBuffer.clear();
        return true;
    }

    void PythonProxy::closeHandles()
    {
        if (m_toChild) { CloseHandle(m_toChild);   m_toChild = nullptr; }
        if (m_fromChild) { CloseHandle(m_fromChild); m_fromChild = nullptr; }
        if (m_process) { CloseHandle(m_process);   m_process = nullptr; }
    }

    void PythonProxy::stop()
    {
        std::lock_guard<std::mutex> lock(m_mutex);
        if (!m_running)
            return;
        writeLine("quit");
        if (m_toChild) { CloseHandle(m_toChild); m_toChild = nullptr; }   // EOF fuer Python
        if (WaitForSingleObject(m_process, 3000) == WAIT_TIMEOUT)
            TerminateProcess(m_process, 1);
        closeHandles();
        m_running = false;
    }

    bool PythonProxy::writeLine(const std::string& line)
    {
        std::string data = line + "\n";
        DWORD written = 0;
        return WriteFile(m_toChild, data.data(), static_cast<DWORD>(data.size()), &written, nullptr)
            && written == data.size();
    }

    bool PythonProxy::readLine(std::string& line)
    {
        for (;;)
        {
            size_t pos = m_readBuffer.find('\n');
            if (pos != std::string::npos)
            {
                line = m_readBuffer.substr(0, pos);
                if (!line.empty() && line.back() == '\r')
                    line.pop_back();
                m_readBuffer.erase(0, pos + 1);
                return true;
            }
            char buf[4096];
            DWORD n = 0;
            if (!ReadFile(m_fromChild, buf, sizeof(buf), &n, nullptr) || n == 0)
                return false;   // Python wurde beendet
            m_readBuffer.append(buf, n);
        }
    }

#else  // POSIX

    bool PythonProxy::start()
    {
        if (m_running)
            return true;

        int in[2], out[2];   // in: wir -> Python, out: Python -> wir
        if (pipe(in) != 0 || pipe(out) != 0)
        {
            m_lastMessage = "pipe() failed";
            return false;
        }

        std::string script = m_scriptDir + "/python_server.py";
        m_pid = fork();
        if (m_pid == 0)
        {
            dup2(in[0], STDIN_FILENO);
            dup2(out[1], STDOUT_FILENO);
            close(in[0]); close(in[1]); close(out[0]); close(out[1]);
            execlp(m_pythonExe.c_str(), m_pythonExe.c_str(), "-u", script.c_str(), (char*)nullptr);
            _exit(127);   // exec fehlgeschlagen
        }
        close(in[0]);
        close(out[1]);
        if (m_pid < 0)
        {
            close(in[1]); close(out[0]);
            m_lastMessage = "fork() fehlgeschlagen";
            return false;
        }
        m_toChild = in[1];
        m_fromChild = out[0];
        signal(SIGPIPE, SIG_IGN);   // Schreiben auf beendetes Python soll nicht abstuerzen
        m_running = true;
        m_readBuffer.clear();
        return true;
    }

    void PythonProxy::closeHandles()
    {
        if (m_toChild >= 0) { close(m_toChild);   m_toChild = -1; }
        if (m_fromChild >= 0) { close(m_fromChild); m_fromChild = -1; }
        if (m_pid > 0)
        {
            int status = 0;
            for (int i = 0; i < 30 && waitpid(m_pid, &status, WNOHANG) == 0; ++i)
                usleep(100000);
            if (waitpid(m_pid, &status, WNOHANG) == 0)
            {
                kill(m_pid, SIGKILL);
                waitpid(m_pid, &status, 0);
            }
            m_pid = -1;
        }
    }

    void PythonProxy::stop()
    {
        std::lock_guard<std::mutex> lock(m_mutex);
        if (!m_running)
            return;
        writeLine("quit");
        if (m_toChild >= 0) { close(m_toChild); m_toChild = -1; }   // EOF fuer Python
        closeHandles();
        m_running = false;
    }

    bool PythonProxy::writeLine(const std::string& line)
    {
        std::string data = line + "\n";
        const char* p = data.data();
        size_t left = data.size();
        while (left > 0)
        {
            ssize_t n = write(m_toChild, p, left);
            if (n <= 0)
                return false;
            p += n;
            left -= static_cast<size_t>(n);
        }
        return true;
    }

    bool PythonProxy::readLine(std::string& line)
    {
        for (;;)
        {
            size_t pos = m_readBuffer.find('\n');
            if (pos != std::string::npos)
            {
                line = m_readBuffer.substr(0, pos);
                m_readBuffer.erase(0, pos + 1);
                return true;
            }
            char buf[4096];
            ssize_t n = read(m_fromChild, buf, sizeof(buf));
            if (n <= 0)
                return false;   // Python wurde beendet
            m_readBuffer.append(buf, static_cast<size_t>(n));
        }
    }

#endif

    // ---------------------------------------------------------------------------
    // commands
    // ---------------------------------------------------------------------------
    bool PythonProxy::call(const std::vector<std::string>& request, std::string& result)
    {
        std::lock_guard<std::mutex> lock(m_mutex);

        std::string line;
        for (size_t i = 0; i < request.size(); ++i)
        {
            if (request[i].find_first_of("\t\r\n") != std::string::npos)
            {
                m_lastMessage = "bad argument" + request[i];
                return false;
            }
            if (i > 0)
                line += '\t';
            line += request[i];
        }

        if (!start())
            return false;

        std::string response; DWORD process_status;
        if (
               !writeLine(line)
            || !readLine(response)
            )
        {
            process_status = GetLastError();
            m_lastMessage = "Lost connection, will restart at next call " + std::to_string(process_status);
            closeHandles();
            m_running = false;
            return false;
        }

        size_t tab = response.find('\t');
        std::string status = response.substr(0, tab);
        std::string payload = (tab == std::string::npos) ? "" : unescape(response.substr(tab + 1));

        if (status == "OK")
        {
            result = payload;
            return true;
        }
        m_lastMessage = (status == "ERR") ? "Python error:\n" + payload
            : "unexpected result: " + response;
        return false;
    }

    bool PythonProxy::test_python_integration(int x, int y)
    {
        std::string result;
        if (!call({ "test_python_integration", std::to_string(x), std::to_string(y) }, result))
            return false;

        long long value = 0;
        try
        {
            value = std::stoll(result);
        }
        catch (...)
        {
            m_lastMessage = "result is not a number: " + result;
            return false;
        }

        const long long expected = static_cast<long long>(x) * y;
        if (value != expected)
        {
            m_lastMessage = "wrong result, expected: " + std::to_string(expected)
                + ", got " + std::to_string(value);
            return false;
        }
        m_lastMessage = "OK: " + std::to_string(value) + "\n";
        return true;
    }
}