"""Set this process to IDLE priority and report the result (GetPriorityClass)."""
import ctypes
from ctypes import wintypes

PRIORITY = None
try:
    _k = ctypes.windll.kernel32
    _k.GetCurrentProcess.restype = wintypes.HANDLE
    _k.GetCurrentProcess.argtypes = []
    _k.SetPriorityClass.argtypes = [wintypes.HANDLE, wintypes.DWORD]
    _k.SetPriorityClass.restype = wintypes.BOOL
    _k.GetPriorityClass.argtypes = [wintypes.HANDLE]
    _k.GetPriorityClass.restype = wintypes.DWORD
    _h = _k.GetCurrentProcess()
    _k.SetPriorityClass(_h, 0x40)  # IDLE_PRIORITY_CLASS
    PRIORITY = _k.GetPriorityClass(_h)
except Exception as ex:
    PRIORITY = 'error %r' % (ex,)


def banner():
    return 'priority class = %s' % (hex(PRIORITY) if isinstance(PRIORITY, int) else PRIORITY)
