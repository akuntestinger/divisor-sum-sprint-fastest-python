"""Exact divisor sums sigma(X) for X < 2^62, as fast as pure Python allows.

Strategy (chosen by measured microbenchmarks, see repo history):
  * strip prime factors <= 1000 with one C-level gcd against their primorial
    (~1.2 us, vs ~7.7 us of Python trial division);
  * perfect square / cube short-circuit (a prime square near 2^62 would
    otherwise cost a full Pollard rho walk);
  * deterministic Miller-Rabin for 64-bit integers (7 known bases; 3 bases
    below 2^32) decides primality;
  * a second primorial gcd catches factors in 1009..10000 before rho;
  * hard semiprimes are split with Brent's Pollard rho, accumulating the
    batch product without a mod inside each unrolled block of 8 steps
    (measured ~16% fewer CPU microseconds per step than modding every step),
    with a gcd every 128 steps, backtracking, and deterministic restarts.

Input:  the single <id>.in file in $MAKEFUN_INPUT_DIR (default /input),
        holding N then N integers, one per line.
Output: sigma(X) per line in <id>.out under $MAKEFUN_OUTPUT_DIR
        (default /output).  With no input file, stdin/stdout are used.
"""

import os
import sys
from math import gcd, isqrt

# Product of the primes <= 1000 (1380 bits) and of the primes in
# 1009..10000 (12898 bits).  Hex literals parse at compile time.
_P1000 = 0xbe0f0c31d0243c3e18b15e7eb8fd4a97f3ae4a5a61753efe596658ed204dbc89152cce4f6d45ff31e75e47af0d9ee0769cc2359ed51b3d07670fa3841bfb1ab25c81a32286bc76a00d1099cda6579441ac501c02fc26f0af5f8cc3be08a0bf94463ca1907448cce8674a9e295c0ae0e69e87c82733ac3152cbb92ef1bcbd031323b19855bf71377f659746fb77fab5061f6f26bf8cac3eb81bfac313af73f48414820594f2bbfa1772ed42696
_PCHUNK = 0x2826cf2c5bcf1dd205c9ec7b5b9360afd8098eeb0220633031dccc23d7e4b24231a20c2dfbd41428fa3d488af20c3293a8bc101ebbf53975cbdafcbd43e246cfa61353f5d6c3071a278f3ebb46efd2dc288ccbbb580e91b870161fbf7a825748e70643b9c157695ff41158b7c1b5b7db2c667d6d9e61c2026a892298ed12443453d902647b87f9196d518cad03abc8428cd6fd66651c4e998be6081db858f136ea15f34c00ad5694b8e50e636a67947e09bbd6935237046f9c1de990c7b7165bea8361e7c0319f5ecb4fb55e31a7590a0210d4def5202e6fcc5a6edcdb219af384f0b43fba0fdedd113f7c8d7e2037b81a22842e4580272de9bc88236062461b5fe66f09e9353650265e098f7a72dc0e1892069f7cb28e8c02f192c8202ca8b8d17b4370d0b5841542c22cdabdffa0828f47830afa7a76e4b54ac13ec3b022cb9851ddb3cf965ccc7fd383a19c9f9d2f1e7db798ae9bd1c3ccfb2f940848313139b8107e2b258545ca52c49647aa706fc2f3d405f4b56ca345851c9cd6813fe708eb7402ca67d925bf5ef7717ddeb3d51149c13b217903e3b81b42fecf98c2733ebace10457ea643ec71a6d00676d3effa88895916dd2b633e971f1fe61c2864b6ca93a1d20b5c0185abb0c0bdbe3f800876c77f88ac2d0be08741f0edaea72c6a38655fe4a000f1848185833a7a62e2aab60a2e8f0d13a2c2a71359d79e4aac779f25f654267d143f56d33521f1e26f139c58d32c3e62fe616e4b4c0e3a76a4a7b3679f19a2df7fc0c8828b460c4ea61d30fbb926a6eac4140bb738c894dac3f6cd1324fd1615e264abab4cfe28783d2ef9a97d33ce8b7e54537ab2e286cd08e6945364112579865f985d0c8d4d30579f33c6d0f1b5e54dd23ecb3424bbc7d8bd1165338d6a6acad3696c73e90ecc7867a7482ca564462830039714d83e31f8b90da9ed4709e325cad9ec7fd67a28235f3998c918d505237e9baf23373bac09df7db3a458632dfeaaeef1b794ea6d8df73499fc84cb771dde43bacbe5b61be658b9eb17846bfac5f7853b372f4c753b8618179bb5410fd790d0f1225056912c0c4b2bad61b98327ef04a50cf0a951e0eb5fe0c05d63b73c3a1b686a1b5189a732cfe0683bdbb9a5e2d3a0c8b7a0f50bf6572c7c2b3b391fbe0030f0a45396985f096f42086360344982af5766cea7d02f7677b570aa9406427f8a707e080b368f5b28e88d0f1c0d53647c9efb3a4e8643e1a35fdce42f3a7a688d7f4d5d848e10b8aa4787cae2790c3945b14ad90d12a59b440911cd342c3a1fff27d723244d9c8d62f0cb123a7fc1fdb9d56bd74f9f08ef4dc46642f847a023dae4f0bd54f144156836507ab4b984b0291e056bab86b2944c27b5a6f226be8c682b7f9affe7ef21034cc9654d0ab95e6419fabf08798d22154a4048900f5a98960ca6b382696867681a1b8adf718234b15bc8a1faff1105f2caa0e50a83090329257b726d6e1a5f4ccc14c16fe28d4ad7efb2556122def1e592d0aad96d1e510ceef55f726379cd37e20ad25a2ffdb116d94522686f32086616a3b5af1a404e131e9a7233b7b660d24ea64be113f49d1a4bb6f6758b92b95b866b6d4ad90fd390bdefaf825e9603bf9a59785b4196de947c0490fe44c907e242f83d292ab381ddfb8cefd72f57cc16f4387eb231cfeb814ac07b83b9549de9184e1317fd2f1769abaf51a5c946c67efd88884a600e268f6cc07931a243b0b66d1cb74230968a10169c58651801244effafac7cd1b246803d4782371d534909bd1aa2159f004b9303276de80195734279f9c625b355613ff0c958a401b167ac9e2d4f087b05d3a7375c00dd7aa811d34bfa905259d0b1a21786890d00c35ed356bbc34561445884c0dd9ea2439825e09f355aff32be24a480cf0f567ad0ef9961b1dddca28401d180c5a10744f721943d509a0384bc1ecd7f81a9c52a89bd4c59f9c0ffcdca3b239c80853ad85dc60feaede11610a96a44e221f73df4c8d7d3aa3f05d9fd9a5f064a788e85198c11b202bb3d5bda158453e23909840cb2322dc0254f1845f7f8b7c36fb52e79d651bc0b1df064ed11c4f6e33b577dc64de08d6a14f7fe77b589e1e8d51227f66ad24b98c62f9ef59f8684e96fc3d53b12e2a397316cd6acdb5e35c19b19404a44178b893b11bbfa36b80b28bb47d41f31f891f1589a5adf2979c4132585f988477a3ecafa92168c5282c63d1372cba05235970d0f21793dd114bf0a1bae18f5d639c6f302845cabc30faf739

_PRIMES = None  # lazy sieve up to 10000, built on first small-factor hit


def _primes():
    global _PRIMES
    if _PRIMES is None:
        n = 10000
        sieve = bytearray(b"\x01") * (n + 1)
        sieve[0:2] = b"\x00\x00"
        for i in range(2, 101):
            if sieve[i]:
                step = i
                start = i * i
                sieve[start::step] = b"\x00" * ((n - start) // step + 1)
        _PRIMES = [i for i in range(n + 1) if sieve[i]]
    return _PRIMES


def _extract(n, g, primes, mult, out):
    """Divide every prime factor named by squarefree g out of n.

    g is gcd(n, primorial), so it is the product of the distinct primes
    from `primes` that divide n, each to the first power.  Exponents in n
    are counted by repeated division.  Returns the remaining cofactor.
    """
    for p in primes:
        if p * p > g:
            break
        if g % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            out[p] = out.get(p, 0) + e * mult
            g //= p
            if g == 1:
                return n
    if g > 1:
        # Whatever is left of g is a single prime factor of n.
        p = g
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        out[p] = out.get(p, 0) + e * mult
    return n


def _is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64 (n odd, no factor <= 1000)."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 4294967296:
        bases = (2, 7, 61)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _brent(n):
    """One nontrivial factor of composite n, via Brent's Pollard rho.

    Deterministic: the polynomial constant and start are derived from n,
    and restarts walk a fixed sequence, so repeated timing runs see the
    same walk.  The batch product q is accumulated without a mod inside
    each unrolled block of 8 steps and reduced once per block; a gcd is
    taken every 128 steps.
    """
    seed = (n * 0x9E3779B97F4A7C15) >> 33
    c = seed % 1000003 + 1
    while True:
        y = seed % (n - 1) + 1
        r = 1
        q = 1
        g = 1
        ys = y
        x = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                steps = r - k
                if steps > 128:
                    steps = 128
                full = steps >> 3
                for _ in range(full):
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                for _ in range(steps & 7):
                    y = (y * y + c) % n
                    q *= x - y
                q %= n
                g = gcd(q, n)
                k += steps
            r <<= 1
        if g == n:
            # The batch caught both factors at once: replay it step by step.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n and g != 1:
            return g
        # Unlucky polynomial for this n: restart with the next constant.
        c += 1
        seed = seed * 6364136223846793005 + 1442695040888963407


def _factor_into(n, mult, out):
    """Add the prime factorization of n (exponents scaled by mult) to out."""
    stack = [(n, mult)]
    while stack:
        n, mult = stack.pop()
        if n == 1:
            continue
        g = gcd(n, _P1000)
        if g > 1:
            n = _extract(n, g, _primes()[:168], mult, out)
            if n == 1:
                continue
        r = isqrt(n)
        if r * r == n:
            stack.append((r, mult * 2))
            continue
        # Perfect cube: float cube root is only a guess, corrected exactly.
        # Below 1e9 a cube's root is <= 1000, so its factor was already
        # stripped by the primorial gcd above; skip the check there.
        if n > 1000000000:
            r = round(n ** (1.0 / 3.0))
            while (r + 1) * (r + 1) * (r + 1) <= n:
                r += 1
            while r * r * r > n:
                r -= 1
            if r * r * r == n:
                stack.append((r, mult * 3))
                continue
        if _is_prime(n):
            out[n] = out.get(n, 0) + mult
            continue
        g = gcd(n, _PCHUNK)
        if g > 1:
            n = _extract(n, g, _primes()[168:], mult, out)
            if n == 1:
                continue
            stack.append((n, mult))
            continue
        d = _brent(n)
        stack.append((d, mult))
        stack.append((n // d, mult))


def sigma(x, cache):
    hit = cache.get(x)
    if hit is not None:
        return hit
    if x == 1:
        cache[x] = 1
        return 1
    factors = {}
    _factor_into(x, 1, factors)
    total = 1
    for p, e in factors.items():
        if e == 1:
            total *= p + 1
        else:
            total *= (p ** (e + 1) - 1) // (p - 1)
    cache[x] = total
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    try:
        for entry in os.listdir(in_dir):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        name = None
    if name is not None:
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read().split()
    else:
        data = sys.stdin.buffer.read().split()
    if not data:
        return
    nums = list(map(int, data))
    count = nums[0]
    xs = nums[1:1 + count] if count <= len(nums) - 1 else nums[1:]
    cache = {}
    text = "\n".join(str(sigma(x, cache)) for x in xs) + "\n"
    if name is not None:
        try:
            with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
                fh.write(text)
        except OSError:
            os.makedirs(out_dir, exist_ok=True)
            with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
                fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
