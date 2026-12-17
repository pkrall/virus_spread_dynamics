#include "Dialog.h"

INT_PTR Dialog::showModal(HINSTANCE hInstance, HWND parent)
{
    // 'this' is passed as lParam and arrives in WM_INITDIALOG.
    return DialogBoxParamW(hInstance, MAKEINTRESOURCEW(resourceId_), parent,
                           dialogProc, reinterpret_cast<LPARAM>(this));
}

INT_PTR CALLBACK Dialog::dialogProc(HWND hDlg, UINT message, WPARAM wParam, LPARAM lParam)
{
    Dialog* self = nullptr;

    if (message == WM_INITDIALOG) {
        // Store the object pointer in the dialog window so that later messages find it.
        self = reinterpret_cast<Dialog*>(lParam);
        SetWindowLongPtrW(hDlg, DWLP_USER, reinterpret_cast<LONG_PTR>(self));
        self->hWnd_ = hDlg;
    } else {
        self = reinterpret_cast<Dialog*>(GetWindowLongPtrW(hDlg, DWLP_USER));
    }

    // A few messages (e.g. WM_SETFONT) arrive before WM_INITDIALOG: use default handling.
    if (!self)
        return FALSE;

    INT_PTR result = self->handleMessage(message, wParam, lParam);

    if (message == WM_NCDESTROY) {
        // Last message for this window: detach the object.
        SetWindowLongPtrW(hDlg, DWLP_USER, 0);
        self->hWnd_ = nullptr;
    }
    return result;
}

INT_PTR Dialog::handleMessage(UINT message, WPARAM wParam, LPARAM lParam)
{
    switch (message) {
    case WM_INITDIALOG:
        return onInitDialog();

    case WM_COMMAND:
        return onCommand(LOWORD(wParam), HIWORD(wParam), reinterpret_cast<HWND>(lParam));
    }
    return FALSE;   // not handled: Windows applies the default dialog behaviour
}

BOOL Dialog::onCommand(int id, int /*notifyCode*/, HWND /*control*/)
{
    // IDCANCEL is also sent for the Esc key and the close button (X).
    if (id == IDOK || id == IDCANCEL) {
        close(id);
        return TRUE;
    }
    return FALSE;
}
