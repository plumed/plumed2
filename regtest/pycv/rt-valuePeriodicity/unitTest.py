import plumedCommunications as PLMD

from sys import stderr as log

print("Imported my pydist+.", file=log)


def init(action: PLMD.PythonCVInterface):
    return {"COMPONENTS": {"val": {"period": ["0", 1.3]}}}


def mypytest(action: PLMD.PythonCVInterface):
    ret = [action.getStep()]

    return ret
