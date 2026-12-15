import os
from math import gcd, isqrt, prod

# Deterministic Miller-Rabin: tiered bases below 2.2e12, Sinclair's
# seven bases (proven for all n < 2^64) above that.
def is_prime(n):
    if n < 100:
        return n in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
                     53, 59, 61, 67, 71, 73, 79, 83, 89, 97)
    if n % 2 == 0:
        return False
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    for a in bases:
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True

# Product of all primes up to bound, built by sieve + chunked product tree.
def primorial(bound):
    sieve = bytearray(b'\x01') * (bound + 1)
    sieve[0:2] = b'\x00\x00'
    for i in range(2, isqrt(bound) + 1):
        if sieve[i]:
            sieve[i * i::i] = b'\x00' * ((bound - i * i) // i + 1)
    primes = []
    i = sieve.find(1, 2)
    while i > 0:
        primes.append(i)
        i = sieve.find(1, i + 1)
    chunks = [prod(primes[i:i + 64]) for i in range(0, len(primes), 64)]
    while len(chunks) > 1:
        chunks = [chunks[i] * chunks[i + 1] if i + 1 < len(chunks) else chunks[i]
                  for i in range(0, len(chunks), 2)]
    return chunks[0]

# gcd(n, prim) for every n at once: remainder tree over the product tree
# of the inputs, so the big primorial is reduced once, not once per number.
def batch_gcd(nums, prim):
    levels = [nums]
    while len(levels[-1]) > 1:
        cur = levels[-1]
        levels.append([cur[i] * cur[i + 1] if i + 1 < len(cur) else cur[i]
                       for i in range(0, len(cur), 2)])
    rems = [prim % levels[-1][0]]
    for lvl in range(len(levels) - 1, 0, -1):
        child = levels[lvl - 1]
        new = []
        for i, r in enumerate(rems):
            new.append(r % child[2 * i])
            if 2 * i + 1 < len(child):
                new.append(r % child[2 * i + 1])
        rems = new
    return [gcd(n, r) for n, r in zip(nums, rems)]

# Pollard-Brent on up to eight composites at once. The lanes share one
# polynomial x^2 + c and one packed modulus (their product), so each
# big-integer step advances every lane in C; a lane that splits is
# removed and the rest repack onto the smaller modulus. Differences
# against the block anchor accumulate into q (mod every two steps)
# and one gcd per 64 steps tests all lanes.
def brent(lanes, c, stack, retry):
    mod = prod(lane[0] for lane in lanes)
    x = 2
    q = 1
    r = 1
    while lanes:
        anchor = x
        for _ in range(r // 4):
            x = (x * x + c) % mod
            x = (x * x + c) % mod
            x = (x * x + c) % mod
            x = (x * x + c) % mod
        for _ in range(r % 4):
            x = (x * x + c) % mod
        k = 0
        while k < r and lanes:
            ys = x
            m = 64 if r - k >= 64 else r - k
            if m % 4:
                for _ in range(m % 4):
                    x = (x * x + c) % mod
                    q = q * (anchor - x) % mod
                k += m % 4
                m -= m % 4
            for _ in range(m // 4):
                x = (x * x + c) % mod
                d = anchor - x
                x = (x * x + c) % mod
                q = q * d * (anchor - x) % mod
                x = (x * x + c) % mod
                d = anchor - x
                x = (x * x + c) % mod
                q = q * d * (anchor - x) % mod
            k += m
            g = gcd(q, mod)
            if g > 1:
                keep = []
                for n, out in lanes:
                    if gcd(g, n) == 1:
                        keep.append([n, out])
                        continue
                    a = anchor % n
                    y = ys % n
                    found = 0
                    for _ in range(66):
                        y = (y * y + c) % n
                        d = gcd(a - y, n)
                        if d > 1:
                            found = d
                            break
                    if 1 < found < n:
                        stack.append((found, out))
                        stack.append((n // found, out))
                    else:
                        retry.append((n, out, c + 2))
                lanes = keep
                if lanes:
                    mod = prod(lane[0] for lane in lanes)
                    x %= mod
                    anchor %= mod
                    q = 1
        r *= 2
        if r > 1 << 21:
            for n, out in lanes:
                retry.append((n, out, c + 2))
            return

def solve(nums):
    uniq = list(dict.fromkeys(nums))
    prim = primorial(1000 if len(uniq) <= 16 else 10000)
    if len(uniq) <= 16:
        gs = [gcd(n, prim) for n in uniq]
    else:
        gs = batch_gcd(uniq, prim)
    answers = {}
    stack = []
    for n, g in zip(uniq, gs):
        out = []
        answers[n] = out
        if g == 1:
            stack.append((n, out))
            continue
        # g holds each prime factor <= bound once; peel further layers
        # of the same primes off the cofactor with cheap 62-bit gcds.
        stack.append((g, out))
        m = n // g
        while m > 1:
            h = gcd(m, g)
            if h == 1:
                break
            stack.append((h, out))
            m //= h
        if m > 1:
            stack.append((m, out))
    pool = []
    while stack or pool:
        while stack:
            v, out = stack.pop()
            if v == 1:
                continue
            root = isqrt(v)
            if root * root == v:
                stack.append((root, out))
                stack.append((root, out))
            elif is_prime(v):
                out.append(v)
            else:
                pool.append((v, out, 1))
        if pool:
            pool.sort(key=lambda t: -t[0])
            retry = []
            i = 0
            while i < len(pool):
                group = pool[i:i + 8]
                lanes = [[v, out] for v, out, _ in group]
                brent(lanes, max(t[2] for t in group), stack, retry)
                i += 8
            pool = retry
    return '\n'.join(' '.join(map(str, sorted(answers[n]))) for n in nums) + '\n'

in_dir = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
out_dir = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
name = [f for f in os.listdir(in_dir) if f.endswith('.in')][0]
fd = os.open(os.path.join(in_dir, name), os.O_RDONLY)
data = os.read(fd, 65536)
os.close(fd)
out = solve(list(map(int, data.split()))[1:]).encode()
fd = os.open(os.path.join(out_dir, name[:-3] + '.out'),
             os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
os.write(fd, out)
os.close(fd)
os._exit(0)
