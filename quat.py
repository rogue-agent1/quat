#!/usr/bin/env python3
"""Quaternion math for 3D rotations. Zero dependencies."""
import math, sys

class Quat:
    def __init__(self, w=1, x=0, y=0, z=0):
        self.w, self.x, self.y, self.z = float(w), float(x), float(y), float(z)

    @staticmethod
    def from_axis_angle(axis, angle):
        ha = angle/2; s = math.sin(ha)
        m = math.sqrt(axis[0]**2+axis[1]**2+axis[2]**2)
        if m == 0: return Quat()
        return Quat(math.cos(ha), axis[0]/m*s, axis[1]/m*s, axis[2]/m*s)

    @staticmethod
    def from_euler(yaw, pitch, roll):
        cy,sy = math.cos(yaw/2),math.sin(yaw/2)
        cp,sp = math.cos(pitch/2),math.sin(pitch/2)
        cr,sr = math.cos(roll/2),math.sin(roll/2)
        return Quat(cr*cp*cy+sr*sp*sy, sr*cp*cy-cr*sp*sy, cr*sp*cy+sr*cp*sy, cr*cp*sy-sr*sp*cy)

    def __mul__(self, o):
        if isinstance(o, Quat):
            return Quat(self.w*o.w-self.x*o.x-self.y*o.y-self.z*o.z,
                       self.w*o.x+self.x*o.w+self.y*o.z-self.z*o.y,
                       self.w*o.y-self.x*o.z+self.y*o.w+self.z*o.x,
                       self.w*o.z+self.x*o.y-self.y*o.x+self.z*o.w)
        return NotImplemented

    def conjugate(self): return Quat(self.w, -self.x, -self.y, -self.z)
    def mag(self): return math.sqrt(self.w**2+self.x**2+self.y**2+self.z**2)
    def norm(self):
        m = self.mag()
        return Quat(self.w/m, self.x/m, self.y/m, self.z/m) if m > 0 else Quat()
    def inverse(self):
        m2 = self.w**2+self.x**2+self.y**2+self.z**2
        return Quat(self.w/m2, -self.x/m2, -self.y/m2, -self.z/m2)

    def rotate_vec(self, v):
        q = Quat(0, v[0], v[1], v[2])
        r = self * q * self.conjugate()
        return (r.x, r.y, r.z)

    def to_matrix(self):
        w,x,y,z = self.w,self.x,self.y,self.z
        return [[1-2*(y*y+z*z), 2*(x*y-w*z), 2*(x*z+w*y)],
                [2*(x*y+w*z), 1-2*(x*x+z*z), 2*(y*z-w*x)],
                [2*(x*z-w*y), 2*(y*z+w*x), 1-2*(x*x+y*y)]]

    def to_axis_angle(self):
        n = self.norm()
        angle = 2*math.acos(max(-1, min(1, n.w)))
        s = math.sqrt(1-n.w**2)
        if s < 1e-10: return (1,0,0), 0
        return (n.x/s, n.y/s, n.z/s), angle

    @staticmethod
    def slerp(a, b, t):
        dot = a.w*b.w+a.x*b.x+a.y*b.y+a.z*b.z
        if dot < 0: b = Quat(-b.w,-b.x,-b.y,-b.z); dot = -dot
        if dot > 0.9995:
            r = Quat(a.w+(b.w-a.w)*t, a.x+(b.x-a.x)*t, a.y+(b.y-a.y)*t, a.z+(b.z-a.z)*t)
            return r.norm()
        theta = math.acos(dot)
        return Quat(*(((a_c*math.sin((1-t)*theta)+b_c*math.sin(t*theta))/math.sin(theta))
                      for a_c,b_c in zip([a.w,a.x,a.y,a.z],[b.w,b.x,b.y,b.z])))

    def __repr__(self): return f"Quat({self.w:.4f}, {self.x:.4f}, {self.y:.4f}, {self.z:.4f})"

if __name__ == "__main__":
    q = Quat.from_axis_angle((0,1,0), math.pi/2)
    v = q.rotate_vec((1,0,0))
    print(f"Rotated (1,0,0) by 90° around Y: ({v[0]:.3f}, {v[1]:.3f}, {v[2]:.3f})")
