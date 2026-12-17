#pragma once

#include <windows.h>

// Base class for Win32 dialogs that are defined as a dialog resource (.rc).
// Derive from it and override onInitDialog() / onCommand() / handleMessage().
class Dialog {
public:
    explicit Dialog(int resourceId) : resourceId_(resourceId) {}
    virtual ~Dialog() = default;

    // A dialog object is bound to one window, so copying makes no sense.
    Dialog(const Dialog&) = delete;
    Dialog& operator=(const Dialog&) = delete;

    // Shows the dialog modally and blocks until it is closed.
    // Returns the value passed to close() (e.g. IDOK or IDCANCEL), or -1 on error.
    INT_PTR showModal(HINSTANCE hInstance, HWND parent);

protected:
    // Called once when the dialog has been created, before it becomes visible.
    // Return TRUE to let Windows set the focus to the first control.
    virtual BOOL onInitDialog() { return TRUE; }

    // Called for WM_COMMAND (buttons, edit notifications, ...).
    // The default implementation closes the dialog on IDOK and IDCANCEL.
    virtual BOOL onCommand(int id, int notifyCode, HWND control);

    // Central message handler; override it to handle further messages
    // and call Dialog::handleMessage() for everything else.
    virtual INT_PTR handleMessage(UINT message, WPARAM wParam, LPARAM lParam);

    // Closes a modal dialog; result is returned by showModal().
    void close(INT_PTR result) { EndDialog(hWnd_, result); }

    // Window handle of the dialog (valid between WM_INITDIALOG and WM_NCDESTROY).
    HWND hwnd() const { return hWnd_; }

private:
    // Static callback required by the Win32 API; forwards to the C++ object.
    static INT_PTR CALLBACK dialogProc(HWND hDlg, UINT message, WPARAM wParam, LPARAM lParam);

    int resourceId_;
    HWND hWnd_ = nullptr;
};
