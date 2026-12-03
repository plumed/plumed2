import plumedCommunications as PLMD

from sys import stderr as log

print("Imported my pydist+.", file=log)

initForF = {"Value": PLMD.defaults.COMPONENT_NODEV}


def function(action: PLMD.PythonFunction):
    arg = [action.argument(0), action.argument(1)]
    return arg[0] * arg[0] * arg[1]
