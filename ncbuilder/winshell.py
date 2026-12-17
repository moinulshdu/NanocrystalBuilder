"""Windows taskbar identity for the main window.

Python apps run inside pythonw.exe, so without help Windows pins "Python" to the
taskbar: the pinned button shows the Python icon and starts Python with nothing
to run. Setting the window's AppUserModel properties tells the taskbar the app's
own name, icon and start command, so a pinned button shows the Nanocrystal
Builder icon and starts the app.

Only the Windows shell is touched (through ctypes, no extra packages). On other
systems, or if anything fails, every function does nothing.
"""
import os
import sys

APP_ID = "moinulshdu.NanocrystalBuilder"
APP_NAME = "Nanocrystal Builder"

_FMTID = "{9F4C2855-9F79-4B39-A8D0-E1D42DE1D5F3}"   # System.AppUserModel.*
_PID_RELAUNCH_COMMAND, _PID_RELAUNCH_ICON, _PID_RELAUNCH_NAME, _PID_ID = 2, 3, 4, 5
_IID_IPROPERTYSTORE = "{886D8EEB-8CF2-4446-8D02-CDBA1DBDCF99}"
_VT_EMPTY, _VT_LPWSTR = 0, 31


def set_process_id():
    """Give the whole process the app's own taskbar identity (call before any window is shown)."""
    if not sys.platform.startswith("win"):
        return
    try:
        import ctypes
        ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID(APP_ID)
    except Exception:
        pass


def relaunch_command(app_dir):
    """The command a pinned taskbar button runs: pythonw.exe (no console) with the app's .pyw file."""
    exe = sys.executable or "pythonw.exe"
    folder, name = os.path.split(exe)
    if name.lower() == "python.exe" and os.path.isfile(os.path.join(folder, "pythonw.exe")):
        exe = os.path.join(folder, "pythonw.exe")
    script = os.path.join(app_dir, "Nanocrystal Builder.pyw")
    return '"%s" "%s"' % (exe, script)


def _store(hwnd):
    import ctypes
    from ctypes import wintypes

    class GUID(ctypes.Structure):
        _fields_ = [("d1", wintypes.DWORD), ("d2", wintypes.WORD), ("d3", wintypes.WORD), ("d4", ctypes.c_ubyte * 8)]

    def guid(text):
        g = GUID()
        ctypes.oledll.ole32.CLSIDFromString(ctypes.c_wchar_p(text), ctypes.byref(g))
        return g

    class PROPERTYKEY(ctypes.Structure):
        _fields_ = [("fmtid", GUID), ("pid", wintypes.DWORD)]

    class PROPVARIANT(ctypes.Structure):
        _fields_ = [("vt", ctypes.c_ushort), ("r1", ctypes.c_ushort), ("r2", ctypes.c_ushort), ("r3", ctypes.c_ushort),
                    ("value", ctypes.c_void_p), ("pad", ctypes.c_void_p)]

    ps = ctypes.c_void_p()
    shell32 = ctypes.windll.shell32
    shell32.SHGetPropertyStoreForWindow.argtypes = [wintypes.HWND, ctypes.POINTER(GUID), ctypes.POINTER(ctypes.c_void_p)]
    hr = shell32.SHGetPropertyStoreForWindow(wintypes.HWND(hwnd), ctypes.byref(guid(_IID_IPROPERTYSTORE)), ctypes.byref(ps))
    if hr != 0 or not ps.value:
        raise OSError("no property store for the window")
    vtbl = ctypes.cast(ctypes.cast(ps, ctypes.POINTER(ctypes.c_void_p))[0], ctypes.POINTER(ctypes.c_void_p))
    # IPropertyStore: 0 QueryInterface, 1 AddRef, 2 Release, 3 GetCount, 4 GetAt, 5 GetValue, 6 SetValue, 7 Commit
    proto = ctypes.WINFUNCTYPE(ctypes.c_long, ctypes.c_void_p, ctypes.POINTER(PROPERTYKEY), ctypes.POINTER(PROPVARIANT))
    set_value = proto(vtbl[6])
    commit = ctypes.WINFUNCTYPE(ctypes.c_long, ctypes.c_void_p)(vtbl[7])
    release = ctypes.WINFUNCTYPE(ctypes.c_ulong, ctypes.c_void_p)(vtbl[2])
    fmt = guid(_FMTID)
    keep = []   # keeps the strings alive until Commit

    def put(pid, text):
        key = PROPERTYKEY(fmt, pid)
        pv = PROPVARIANT()
        if text is None:
            pv.vt = _VT_EMPTY
        else:
            buf = ctypes.create_unicode_buffer(text)
            keep.append(buf)
            pv.vt, pv.value = _VT_LPWSTR, ctypes.cast(buf, ctypes.c_void_p).value
        set_value(ps, ctypes.byref(key), ctypes.byref(pv))

    return put, (lambda: commit(ps)), (lambda: release(ps))


def set_window_identity(hwnd, app_dir, icon_path):
    """Set the window's taskbar ID, name, icon and relaunch command. Returns True if it worked."""
    if not sys.platform.startswith("win") or not hwnd:
        return False
    try:
        put, commit, release = _store(hwnd)
        try:
            # the ID goes last: the taskbar reads the others when the ID is set
            put(_PID_RELAUNCH_COMMAND, relaunch_command(app_dir))
            put(_PID_RELAUNCH_NAME, APP_NAME)
            put(_PID_RELAUNCH_ICON, "%s,0" % icon_path)
            put(_PID_ID, APP_ID)
            commit()
        finally:
            release()
        return True
    except Exception:
        return False


def clear_window_identity(hwnd):
    """Remove the properties again; Windows asks for this before the window is destroyed."""
    if not sys.platform.startswith("win") or not hwnd:
        return
    try:
        put, commit, release = _store(hwnd)
        try:
            for pid in (_PID_ID, _PID_RELAUNCH_COMMAND, _PID_RELAUNCH_NAME, _PID_RELAUNCH_ICON):
                put(pid, None)
            commit()
        finally:
            release()
    except Exception:
        pass
