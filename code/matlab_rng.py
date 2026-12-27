"""MATLAB's default rand/randn, written from the published algorithms (no NumPy generator used).

MT19937 (Matsumoto & Nishimura 1998); rng(0) and rng('default') both seed it with 5489.
randn is the 256-layer Marsaglia-Tsang ziggurat. self_test() checks both against the values
MATLAB prints in a fresh session, and rand against NumPy's separate MT19937.
"""
import math
import numpy as np


class MT:
    def __init__(self, seed):
        seed = 5489 if seed == 0 else seed
        s = [seed & 0xffffffff]
        for i in range(1, 624):
            s.append((1812433253 * (s[-1] ^ (s[-1] >> 30)) + i) & 0xffffffff)
        self.s, self.i = s, 624

    def word(self):
        if self.i == 624:
            s = self.s
            for k in range(624):
                y = (s[k] & 0x80000000) | (s[(k + 1) % 624] & 0x7fffffff)
                s[k] = s[(k + 397) % 624] ^ (y >> 1) ^ (0x9908b0df if y & 1 else 0)
            self.i = 0
        y = self.s[self.i]
        self.i += 1
        y ^= y >> 11
        y ^= (y << 7) & 0x9d2c5680
        y ^= (y << 15) & 0xefc60000
        return y ^ (y >> 18)

    def u53(self):
        a, b = self.word() >> 5, self.word() >> 6
        return (a * 67108864 + b) / 9007199254740992.0


def rand(n, seed=0):
    g = MT(seed)
    return np.array([g.u53() for _ in range(n)])


R, M = 3.6541528853610088, 2.0 ** 52
_f = lambda x: math.exp(-0.5 * x * x)
_V = R * _f(R) + math.sqrt(math.pi / 2) * math.erfc(R / math.sqrt(2))
X = [0.0] * 257                       # layer edges; X[256] is the virtual base edge
X[255], X[256] = R, _V / _f(R)
for _i in range(254, 0, -1):
    X[_i] = math.sqrt(-2 * math.log(_V / X[_i + 1 if _i < 255 else 255] + _f(X[_i + 1])))


def randn(n, seed=0):
    g, out = MT(seed), []
    while len(out) < n:
        while True:
            a, b = g.word(), g.word()
            layer = ((b >> 24) + 1) & 255          # 0 is the base strip
            q = ((a >> 3) << 24 | (b & 0xffffff)) - 2 ** 52
            top = X[256] if layer == 0 else X[layer]
            inner = R if layer == 0 else X[layer - 1]
            x = q / M * top
            if abs(x) < inner:
                break
            if layer == 0:
                while True:
                    xx, yy = -math.log(g.u53()) / R, -math.log(g.u53())
                    if yy + yy >= xx * xx:
                        break
                x = math.copysign(R + xx, q)
                break
            if _f(top) + g.u53() * (_f(inner) - _f(top)) < _f(x):
                break
        out.append(x)
    return np.array(out)


def self_test():
    assert np.allclose(rand(5), [0.8147, 0.9058, 0.1270, 0.9134, 0.6324], atol=5e-5)
    assert np.allclose(randn(10), [0.5377, 1.8339, -2.2588, 0.8622, 0.3188,
                                   -1.3077, -0.4336, 0.3426, 3.5784, 2.7694], atol=5e-5)
    assert np.array_equal(rand(5000), np.random.RandomState(5489).random_sample(5000))
    z = randn(200000, 7)
    assert abs(z.mean()) < .01 and abs(z.std() - 1) < .01
    return "generator self-test passed"


if __name__ == "__main__":
    print(self_test())
