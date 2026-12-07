import numpy as np

def loop_xk(xk, x0):
    xk1 = 0.5*xk + 0.5*x0/xk
    return xk1
x0 = 2.0
xk = 5
xk1 = xk
print(xk1)
for idx in range(100):
    xk1 = loop_xk(xk1, x0)
    print(xk1)
    if abs(xk - xk1) < 0.0001:
        break
    else:
        xk = xk1
print(f"sqrt({x0}) ~= {xk}")