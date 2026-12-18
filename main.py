# Exact sigma(x), x<2^62: trial strip, deterministic Miller-Rabin
# below 2^64, Pollard-Brent split, sigma from prime exponents.
import os
from math import gcd, isqrt

sieve = bytearray(b"\x01") * 1001
sieve[0:2] = b"\x00\x00"
for i in range(2, 32):
  if sieve[i]:
    sieve[i*i::i] = b"\x00" * len(sieve[i*i::i])
SMALL = [i for i, ok in enumerate(sieve) if ok]
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

def is_prime(n):
  if n < 2: return False
  for p in SMALL:
    if p * p > n: return True
    if n % p == 0: return n == p
  d, s = n - 1, 0
  while d % 2 == 0:
    d //= 2
    s += 1
  for a in BASES:
    if a % n == 0: continue
    x = pow(a, d, n)
    if x in (1, n - 1): continue
    for _ in range(s - 1):
      x = x * x % n
      if x == n - 1: break
    else:
      return False
  return True

def rho(n):
  # Nontrivial factor; restart with new constant on failure.
  for p in (2, 3):
    if n % p == 0: return p
  c = 1
  while True:
    y, r, g, q = 2, 1, 1, 1
    while g == 1:
      x = y
      for _ in range(r):
        y = (y * y + c) % n
      k = 0
      while k < r and g == 1:
        ys = y
        for _ in range(min(128, r - k)):
          y = (y * y + c) % n
          q = q * abs(x - y) % n
        g = gcd(q, n)
        k += 128
      r *= 2
    if g == n:  # backtrack one step at a time
      g = 1
      while g == 1:
        ys = (ys * ys + c) % n
        g = gcd(abs(x - ys), n)
    if g != n: return g
    c += 1

def factor(n, counts):
  if n == 1: return
  if is_prime(n):
    counts[n] = counts.get(n, 0) + 1
    return
  root = isqrt(n)
  if root * root == n:  # root may itself be composite
    sub = {}
    factor(root, sub)
    for p, e in sub.items():
      counts[p] = counts.get(p, 0) + 2 * e
    return
  d = rho(n)  # neither split part is assumed prime
  factor(d, counts)
  factor(n // d, counts)

def sigma(x):
  counts, n = {}, x
  for p in SMALL:
    if p * p > n: break
    while n % p == 0:
      counts[p] = counts.get(p, 0) + 1
      n //= p
  factor(n, counts)  # leftover factor
  total = 1
  for p, e in counts.items():
    total *= (p ** (e + 1) - 1) // (p - 1)
  return total

def main():
  name = sorted(f for f in os.listdir("/input") if f.endswith(".in"))[0]
  nums = list(map(int, open("/input/" + name).read().split()))
  cache, lines = {}, []
  for x in nums[1:1 + nums[0]]:
    if x not in cache: cache[x] = sigma(x)
    lines.append(str(cache[x]))
  os.makedirs("/output", exist_ok=True)
  open("/output/" + name[:-3] + ".out", "w").write("\n".join(lines) + "\n")

if __name__ == "__main__":
  main()
