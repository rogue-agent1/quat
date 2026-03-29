from quat import Quat
import math
q = Quat.from_axis_angle((0,1,0), math.pi/2)
v = q.rotate_vec((1,0,0))
assert abs(v[0])<0.01 and abs(v[2]-(-1))<0.01
qi = q * q.inverse()
assert abs(qi.w-1)<1e-6
s = Quat.slerp(Quat(), q, 0.5)
assert s.mag() > 0.99
print("Quaternion tests passed")