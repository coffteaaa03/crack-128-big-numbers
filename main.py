import os
from math import gcd, isqrt

PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997)
PRIMORIAL = 0xbe0f0c31d0243c3e18b15e7eb8fd4a97f3ae4a5a61753efe596658ed204dbc89152cce4f6d45ff31e75e47af0d9ee0769cc2359ed51b3d07670fa3841bfb1ab25c81a32286bc76a00d1099cda6579441ac501c02fc26f0af5f8cc3be08a0bf94463ca1907448cce8674a9e295c0ae0e69e87c82733ac3152cbb92ef1bcbd031323b19855bf71377f659746fb77fab5061f6f26bf8cac3eb81bfac313af73f48414820594f2bbfa1772ed42696
# Pollard p-1 stage exponents: lcm(1..500), then ratios to lcm(1..2000), lcm(1..5000)
E500 = 0xd474c2d4b7330cfeb00f3a1574d81ab823102ec91693c48d9845eb359c0da8609477df49598d1d838c8bb315a5add55bb193f4f790e6ec892e4779986fefd0b8ce5273a38952ee050f1dc5dda487cf80484dd0af21644a26fd100
E2000R = 0x325dbc8b7909c0934a4779bdb0a89c99145a8fb9f02de93ca940d2e0d78538b062804ff2fa8589dc0651494967e4f5d968ffcac6e0f568c024038298da975ad09dfdb97f615621dcca5969926396eb6033a3240e0a584fc3ab456edd93c4c3ee8531e4b9000840c6b329c97f3875643570be44d3b1d9381fb346d0b1dc052e14a9fe7d5983da45a72cd6e5f81929c3050f2ebde229b2c5e3758e7eee978335fc515a31a8ffa4b9d7bf9913b6df110f3cacb60082e0f01b3e500d04b0740c220fc79cf91a7cfb04face1137a76e892b9b1b8582585f12f6450fef60469665eb1ffcb05e5bd51d57ede8fbb7cde0fd7d558af74cee2b055cd9b297e08648dc298b97b51d916d72ba7e1725cb87214
E5000R = 0x236a0d7ba40c2030bb36e27f4fe590a862b3bba61b06e063063efdb06c8a7722e64fd9294823f74d35f9bca0aab216c80ccce5f227d3dca171548e17934a9d6a2fbfa147cf4cd714b8e69c94046d8a2875625536d5ac984cd8cf84d00790c53f50ee3eb505bc20aad8147cbbeddad91c9448eb802c33b51b4c2f7e3e0ee7f8ef01282264f247ce09bec7560ed4702c0ba1b3f9275c57569275f1c1333adb14cc28fc34239492fca966c9c57eaa0d4171866865e80fbe2f18207f7a1eda078b271f859159c30bc643e89a93a83b62a4a9f5136285b71bb40088aa3eb974df0afe7c8349932413ab2bc61d75eae3c6b9322eacac06713bb7d949f23c46976f339859e68680c80fe2375f624ac0f03840995c538d5f661ad5fdeca7df175fe2281e6f8ddff4f449c46f5ba2526ee01e12e7e6e6ce84d9c93bcb2069cd6effd8f96bc0ef4fd83567b1d7ada730c205c8d22c5a557b7c562069e18d0d9c48cf9d62cd8c3f2f45a8a6cb708eef8ca44612eb67fc30f090821e413107801a636599407ead9243ff23b038105dc1ba338218b99645f330446a3da4015ed3d3f00d8065f4dea4baffe1c76abe000a8027c10da21a38ea1a32feda4e4763c8739ea150552d4ddc9f2f02b7ae2a5adc692266feffe488708699a905048b4efd35f9b437131f01e26e092b5fc2affef90bfbdd63a3028ae60fa3c0d8e0ea4835a5e748f86c376d18bdef9afa7df024c9ab0c8dec84ee341eb130287285003eb9adf9980c
INF = 1 << 62
PC = {}

def jacobi(a, n):
    a %= n
    r = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                r = -r
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            r = -r
        a %= n
    return r if n == 1 else 0

def mr(n, bases):
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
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

def is_prime(n):
    # n odd, > 1000, no prime factor <= 1000, not a perfect square.
    # Exact below 2^64: size-adaptive deterministic Miller-Rabin, else
    # Baillie-PSW (strong base-2 + strong Lucas, Selfridge parameters),
    # verified to have no counterexample below 2^64.
    v = PC.get(n)
    if v is not None:
        return v
    if n < 4759123141:
        v = mr(n, (2, 7, 61))
    elif n < 2152302898747:
        v = mr(n, (2, 3, 5, 7, 11))
    elif n < 3474749660383:
        v = mr(n, (2, 3, 5, 7, 11, 13))
    else:
        v = bpsw(n)
    PC[n] = v
    return v

def bpsw(n):
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    x = pow(2, d, n)
    if x != 1 and x != n - 1:
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    D = 5
    while True:
        j = jacobi(D, n)
        if j == -1:
            break
        if j == 0:
            return False
        D = -(D + 2) if D > 0 else -(D - 2)
    dd = n + 1
    ss = (dd & -dd).bit_length() - 1
    dd >>= ss
    # alpha = (1+sqrt(D))/2 in (Z/n)[sqrt(D)]; alpha^dd = a + b*sqrt(D),
    # so V_dd = 2a and U_dd = 2b (mod n).
    a = b = (n + 1) // 2
    for bit in bin(dd)[3:]:
        a, b = (a * a + b * b * D) % n, (2 * a * b) % n
        if bit == '1':
            x = (a + b * D) % n
            y = (a + b) % n
            if x & 1:
                x += n
            if y & 1:
                y += n
            a, b = x // 2, y // 2
    if a == 0 or b == 0:
        return True
    for _ in range(ss - 1):
        a, b = (a * a + b * b * D) % n, (2 * a * b) % n
        if a == 0:
            return True
    return False

def advance(N, y, step, c):
    while step >= 8:
        y = (y * y + c) % N; y = (y * y + c) % N; y = (y * y + c) % N; y = (y * y + c) % N
        y = (y * y + c) % N; y = (y * y + c) % N; y = (y * y + c) % N; y = (y * y + c) % N
        step -= 8
    for _ in range(step):
        y = (y * y + c) % N
    return y

def search(N, x, y, step, c):
    q = 1
    while step >= 8:
        y = (y * y + c) % N; q *= x - y
        y = (y * y + c) % N; q *= x - y
        y = (y * y + c) % N; q *= x - y
        y = (y * y + c) % N; q *= x - y
        y = (y * y + c) % N; q *= x - y
        y = (y * y + c) % N; q *= x - y
        y = (y * y + c) % N; q *= x - y
        y = (y * y + c) % N; q *= x - y
        q %= N
        step -= 8
    for _ in range(step):
        y = (y * y + c) % N
        q = q * (x - y) % N
    return y, q

def backtrack(N, x, ys, c):
    while True:
        ys = (ys * ys + c) % N
        g = gcd(x - ys, N)
        if g > 1:
            return g

def rho_rounds(N, y, r, r_max, c=1):
    # Brent rounds: advance r, then search r against the tortoise.
    # Returns (g, y, x, r, rem): g>1 is the first backtracked gcd, or
    # g=None at the budget boundary with next round size r.
    while r <= r_max:
        x = y
        y = advance(N, y, r, c)
        rem = r
        while rem:
            ys = y
            step = 64 if rem > 64 else rem
            y, q = search(N, x, y, step, c)
            rem -= step
            if gcd(q, N) != 1:
                return backtrack(N, x, ys, c), y, x, r, rem
        r *= 2
    return None, y, None, r, 0

def rho_resume(N, y, x, r, rem, r_max, c=1):
    while rem:
        ys = y
        step = 64 if rem > 64 else rem
        y, q = search(N, x, y, step, c)
        rem -= step
        if gcd(q, N) != 1:
            return backtrack(N, x, ys, c), y, x, r, rem
    return rho_rounds(N, y, r * 2, r_max, c)

def pminus(n, lo, hi, a=2):
    # Stages lo..hi-1 of (500, 2000, 5000); returns (factor or None, a).
    # Stage 0 is cheap and runs after a short rho budget; the expensive
    # extension stages run only after a long budget, so medium factors
    # that rho would find quickly never pay for them.
    stages = (E500, E2000R, E5000R)
    if n < 1 << 52:
        hi = min(hi, 2)
    for E in stages[lo:hi]:
        a = pow(a, E, n)
        g = gcd(a - 1, n)
        if 1 < g < n:
            return g, a
        if g == n:
            return None, a
    return None, a

def classify(m, idxs, outs, cores):
    stack = [m]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        c = round(m ** (1 / 3))
        done = False
        for cc in (c - 1, c, c + 1):
            if cc > 1 and cc * cc * cc == m:
                stack.extend((cc, cc, cc))
                done = True
                break
        if done:
            continue
        if is_prime(m):
            for i in idxs:
                outs[i].append(m)
            continue
        # A few Fermat steps: nearly free, and close-factor semiprimes
        # (e.g. 1000000007 * 1000000009) split immediately.
        a = r + 1
        b2 = a * a - m
        for _ in range(8):
            b = isqrt(b2)
            if b * b == b2:
                stack.append(a - b)
                stack.append(a + b)
                break
            b2 += 2 * a + 1
            a += 1
        else:
            cores.append([m, idxs])

def split_core(core, d, outs, cores):
    n, idxs = core
    classify(d, idxs, outs, cores)
    classify(n // d, idxs, outs, cores)

def finish_single(core, outs, cores, y=2, x=None, r=1, rem=0, c=1, pm_stage=0, pm_a=2):
    n = core[0]
    while True:
        r_max = 256 if pm_stage == 0 else 2048 if pm_stage == 1 else INF
        if rem:
            g, y, x, r, rem = rho_resume(n, y, x, r, rem, r_max, c)
        else:
            g, y, x, r, rem = rho_rounds(n, y, r, r_max, c)
        if g is None:
            if pm_stage == 0:
                d, pm_a = pminus(n, 0, 1)
                pm_stage = 1
            else:
                d, pm_a = pminus(n, 1, 3, pm_a)
                pm_stage = 2
            if d:
                split_core(core, d, outs, cores)
                return
            continue
        if g < n:
            split_core(core, g, outs, cores)
            return
        # Full collision: restart with a different polynomial, no p-1 retry.
        c += 2
        y, x, r, rem, pm_stage = 2 + c, None, 1, 0, 2

def crt(residues, ns):
    Y = 0
    M = 1
    for res, n in zip(residues, ns):
        Y += M * (((res - Y) * pow(M, -1, n)) % n)
        M *= n
    return Y

def process_group(group, outs, cores, y=None, x=None, r=1, rem=0, pm_stage=0, pm_as=None):
    # Packed Pollard-Brent on N = product of the group (CRT: one walk
    # advances every residue at once). Budget rounds first, then Pollard
    # p-1 stages, then resume packed. Unsolved cores regroup with their
    # walk state preserved, so packing survives early splits.
    if y is None:
        for i in range(len(group)):
            for j in range(i + 1, len(group)):
                a, b = group[i], group[j]
                if a[0] == b[0]:
                    cores.append([a[0], a[1] + b[1]])
                    for k, core in enumerate(group):
                        if k != i and k != j:
                            cores.append(core)
                    return
                g = gcd(a[0], b[0])
                if g > 1:
                    for k, core in enumerate(group):
                        if k != i and k != j:
                            cores.append(core)
                    if g < a[0] and g < b[0]:
                        split_core(a, g, outs, cores)
                        split_core(b, g, outs, cores)
                    elif g == a[0]:
                        cores.append(a)
                        split_core(b, g, outs, cores)
                    else:
                        cores.append(b)
                        split_core(a, g, outs, cores)
                    return
        y = 2
        pm_as = [2] * len(group)
    ns = [core[0] for core in group]
    N = 1
    for n in ns:
        N *= n
    while True:
        r_max = 256 if pm_stage == 0 else 2048 if pm_stage == 1 else INF
        if rem:
            g, y, x, r, rem = rho_resume(N, y, x, r, rem, r_max)
        else:
            g, y, x, r, rem = rho_rounds(N, y, r, r_max)
        if g is not None:
            break
        ds = []
        for i, n in enumerate(ns):
            if pm_stage == 0:
                d, pm_as[i] = pminus(n, 0, 1)
            else:
                d, pm_as[i] = pminus(n, 1, 3, pm_as[i])
            ds.append(d)
        pm_stage += 1
        if any(ds):
            unsolved = []
            for core, n, d, pm_a in zip(group, ns, ds, pm_as):
                if d:
                    split_core(core, d, outs, cores)
                else:
                    unsolved.append((core, y % n, pm_a))
            if len(unsolved) == 1:
                core, yy, pm_a = unsolved[0]
                finish_single(core, outs, cores, y=yy, r=r, pm_stage=pm_stage, pm_a=pm_a)
            elif unsolved:
                process_group([u[0] for u in unsolved], outs, cores,
                              y=crt([u[1] for u in unsolved], [u[0][0] for u in unsolved]),
                              r=r, pm_stage=pm_stage, pm_as=[u[2] for u in unsolved])
            return
    unsolved = []
    for core, n, pm_a in zip(group, ns, pm_as):
        d = gcd(g, n)
        if 1 < d < n:
            split_core(core, d, outs, cores)
        elif d == 1:
            unsolved.append((core, y % n, x % n, pm_a))
        else:
            finish_single(core, outs, cores, c=3, pm_stage=2)
    if len(unsolved) == 1:
        core, yy, xx, pm_a = unsolved[0]
        finish_single(core, outs, cores, y=yy, x=xx, r=r, rem=rem, pm_stage=pm_stage, pm_a=pm_a)
    elif unsolved:
        process_group([u[0] for u in unsolved], outs, cores,
                      y=crt([u[1] for u in unsolved], [u[0][0] for u in unsolved]),
                      x=crt([u[2] for u in unsolved], [u[0][0] for u in unsolved]),
                      r=r, rem=rem, pm_stage=pm_stage, pm_as=[u[3] for u in unsolved])

def main():
    indir = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    outdir = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    name = os.listdir(indir)[0]
    with open(indir + '/' + name, 'rb') as f:
        nums = list(map(int, f.read().split()))
    xs = nums[1:1 + nums[0]]
    # Deduplicate: duplicates are allowed and factor only once.
    pos = {}
    uniq = []
    order = []
    for x in xs:
        i = pos.get(x)
        if i is None:
            i = len(uniq)
            pos[x] = i
            uniq.append(x)
        order.append(i)
    outs = [[] for _ in uniq]
    cores = []
    for i, x in enumerate(uniq):
        g = gcd(x, PRIMORIAL)
        if g > 1:
            for p in PRIMES:
                if g == 1:
                    break
                if x % p == 0:
                    while x % p == 0:
                        outs[i].append(p)
                        x //= p
                    g //= p
        if x > 1:
            classify(x, [i], outs, cores)
    while cores:
        if len(cores) == 1:
            finish_single(cores.pop(), outs, cores)
        else:
            process_group([cores.pop() for _ in range(min(4, len(cores)))], outs, cores)
    lines = [' '.join(map(str, sorted(o))) for o in outs]
    out = '\n'.join(lines[i] for i in order) + '\n'
    with open(outdir + '/' + name[:-3] + '.out', 'w') as f:
        f.write(out)

main()
