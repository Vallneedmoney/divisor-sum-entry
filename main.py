# Sum of all positive divisors for up to 128 integers below 2^62.
# Trial-strip small primes, deterministic Miller-Rabin below 2^64,
# exact isqrt for squares, Pollard-Brent (with restarts) for the rest.
from math import gcd, isqrt
import os

SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97)
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)  # exact < 2^64
cache = {}

def is_prime(n):
  if n < 2:
    return False
  d, s = n - 1, 0
  while d % 2 == 0:
    d //= 2
    s += 1
  for a in BASES:
    a %= n
    if not a:
      continue
    x = pow(a, d, n)
    if x in (1, n - 1):
      continue
    for _ in range(s - 1):
      x = x * x % n
      if x == n - 1:
        break
    else:
      return False
  return True

def split(n):
  """A nontrivial factor of composite n, by Pollard-Brent."""
  c = 0
  while True:  # restart with a new constant if a cycle closes empty
    c += 1
    y, r, q, g = 2, 1, 1, 1
    while g == 1:
      x = y
      for _ in range(r):
        y = (y * y + c) % n
      k = 0
      while k < r and g == 1:
        ys = y
        for _ in range(min(128, r - k)):
          y = (y * y + c) % n
          q = q * (x - y) % n
        g, k = gcd(q, n), k + 128
      r *= 2
    if g < n:
      return g
    g = 1  # backtrack through the last batch step by step
    while g == 1:
      ys = (ys * ys + c) % n
      g = gcd(x - ys, n)
    if g < n:
      return g

def factor(n, out):
  """Append the prime factors of n, with multiplicity, to out."""
  if n == 1:
    return
  if is_prime(n):
    out.append(n)
    return
  r = isqrt(n)
  if r * r == n:  # root may be composite; factor it, never assume prime
    f = []
    factor(r, f)
    out += f + f
    return
  d = split(n)
  factor(d, out)
  factor(n // d, out)

def sigma(n):
  if n in cache:
    return cache[n]
  m, fac = n, []
  for p in SMALL:
    if p * p > m:
      break
    while m % p == 0:
      fac.append(p)
      m //= p
  if m > 1:
    factor(m, fac)
  counts = {}
  for p in fac:
    counts[p] = counts.get(p, 0) + 1
  total = 1
  for p, e in counts.items():
    total *= (p ** (e + 1) - 1) // (p - 1)
  cache[n] = total
  return total

name = os.listdir("/input")[0]
data = open("/input/" + name).read().split()
nums = map(int, data[1:1 + int(data[0])])
os.makedirs("/output", exist_ok=True)
with open("/output/" + name.rsplit(".", 1)[0] + ".out", "w") as f:
  f.write("\n".join(str(sigma(n)) for n in nums) + "\n")
