import os
from math import gcd, isqrt, prod


def _small_primes(limit=1000):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i:limit:i] = b"\x00" * ((limit - 1 - i * i) // i + 1)
    return [i for i in range(limit) if sieve[i]]


SMALL = _small_primes()
SMALL_SET = frozenset(SMALL)
_PRIMORIAL = prod(SMALL)
# Deterministic Miller-Rabin bases for every n < 2**64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

# Pollard p-1 stage exponent ratios, in hex. Stage bounds are
# B = 300, 700, 1500, 3000, 6000; the i-th value is
# lcm(1..B_i) / lcm(1..B_{i-1}), so raising the running residue to it
# advances the stage. Decoded lazily, only when a hard composite needs it.
_PM1_HEX = (
    "d014eb91af429abc125f7e4e6ab171e3feaccde1b1323e27eed960a49e0d9ccd76756ccf11e08ce1cd8daf89cbcf54f3570deae5e500",
    "1ae3c40b5a6a20f40c764d3a7b4312d3b427fdee851fe381634b2181e81c9ace01da888fa29bcd2fbd475c3bb949cf092a63f5349b34b068e09f9847318982de3bf6eff050908c72a",
    "1f8d9de494d891cd76e44c0a8549cf0e9970eb7d4c8741eb37790b4a297e30a049105f732c5497ddae3208c32ed432313b30bd1cd7c55d1c60ae4df05713f47228af3679eb0971452746e8f7605bac97f9012fdce1ad16d4f58b75152390928923a1d3d956a19c685d64fab874fc9d53f3a7098690adcd565237b059f2bf8b48d0e3370cbc8452330030eaf2d0eb1403601da",
    "12d37e9fe3e89f968cd9b73ca599c96dcd34dc1902bee2eb83608489ce76ef7e8338e7b91b61cac1f9df47afa60cae1cc9fbc3b40bca410f4540cb7808b13fd41b4fb8fed00bc670f3fb85004367233a00ccc2f27290a633a9b8015d76d9919f8c730cbdecba867fb42712a79772ebaa335f4444bb6edbc1b606551d53ef809e975361aae5cbf271b6d14c8614d2d1ee77d6ac790f23f0d489848561152fbae4c0f5fb52128b5a4cdebdbf40bf6e0d9f814f06a187e98f315a01a96cb15e0fc661f7575a6be91022905a894218f8cdf2c94f42d2efbb9e3ebbb10d3a22c2994b0fee0521e9b567a0c7c0cca601537d1b49f0bc5ef707c02f0394f2f8c6015a9863e42ec366aa1bb032f17638632",
    "290d206e4eb786d935508c45dd37b51e04fab22b54364c7104bb8c5bd3583f3acb4260af912ca37792b16d229c89a8b741a814409f04031c6119613c26fd6d9b6783c9160581079bbb41d1513c78d59cba7f84bdcb321019725149732534ae623a4d6fa3008f9657f3d9fdcd6f439b80ef568a3dd938873e98442778c6f3454f4c4626acf60b2db4fabf536c97a073384256bee71ee3f972e32f539a742105ac840c6908bb2cf3684ab4f73c78b2186cce03e8a23a99c27e43d7931a3996846f5a32b4ca3a505b45aa04334217336aa489dd0373d7b136fc617ab08accfe8659ea8f3975bc016808eed44828ef8818c8f5bbe42c8615f109c8bbe5fbd769c7f59bd29f9d5b5d6e606a034e45ed3cfb492cedbcb7e487acf39a61e08da4af0e749efd05a349d647b2de16823e96d6517c9499deb242f24831143f2447cbe550dd3f04f6dd56a9325e4cac68049328f0a7fcec5e9ef4c91227968712b293ef293adb82c7f3fa716bf5300f3f67c5463cf6d5b25b43a6c640cac1645817bd0826f02f6345163630762b05dc84cc718bdfb9393b038b0c57764bf9d79babab79c8bd9e1cf7f83d5c0dceef4abe148778b1d7c20280ce3237fb0a8fddcef7dc25cfae1a70bab71ae3b4947f57199cbb56c0602336e4be8bbbaa0aeb7cb39364cef2708ccaa7f9a31360c7e2df206ec861746f3fd9541fdb769a133d00af8a373d9d090594e70383cb5b771989aa312ee6fcd6ff578e17e907a8068ca5a2",
)
_PM1 = None

# Products of the primes in [1000,2000), [2000,3000), ..., [9000,10000),
# in hex. One gcd against a chunk tells whether n has a prime factor in
# that range, far cheaper than trial-dividing by every prime there.
_DEEP_HEX = (
    "8256085ec62a91270bb5a2799e08d74f47b63956c30f80e334929388be85d648f5cc82ac8083723014ab1b44f63c99ffa36e74c41ecd6935dc3406e8db6b7e9ff789c031f1f0ef9993a7c6b84a9fcce627b15df341c030a6e058bb5b5fd583a87024faee938720e85b87d1e35fc9c8d5c853ebc5155b41233176557aa7a2bcfbc571f693a8690638976aac38b7c590887d673d57cb7d522378cc977271bf4455fcc6452953ad423dd83119d8405d9cb3045",
    "ef783768c3562c9d2ff09b41e9a936373f11164c68fbb75c0773a7a87b33d102608c35a9c2b116ba83b25440d9a4a84f3838857d29d3db410d09ff9eaf8af16ba75ef34b535a15ac52175d80519911840d957e6fe18f2e4f271db3e3d40ed59a5c6b2b84c544e5627543be70e10b7c2b28181fab67bed1885d633a10637bb8eaaffeb6f9fd5461bcf9ec130f15097711403764a4b5ef213b3ff382fd4f47adfd1c0299ae77c9cee1ac6dcca5ce1b613dbcb28b",
    "110798da0ac51f3b26737166790cbc30529c619c728129826d20fbd9c421eaefdd11825f0538d1cbb5214d1f09e069426527a81d5fa8018474b2cca7aff4681a2ddfc52dbfec7ade55a22b2badc8182ab181341e46c877a76bd5c50244f275a97936bc661fee6250c06e129713e8b1c16cd33aa8b3e1885286df071a514e55120334b488889002f383234476ad9efb27a0d085b970197d7141987b23ed4136ef70a6145a6301bcaaaee54197fe34099199",
    "b3939018ef6ea5a24af6ba4fd95fea49395e70044ff7125ae748692596a8f4db532e4375e5dd68304e22632ab1e2f488419012dbe4d50bd8b15fbcfc92ccc89191589f41aad9f62033219daa2da01e9a7411ea334492676ce8cd490068a696a51ad6ca6f23b169e8b253669899eecba64e0da584476af26773ed1311ac7d023b8008b5da0cf3072c48bdf647dd0865c4329b09689d3d985c7a9c63201350d57b9df8d6a36cfb8abba4e8bd46259f74603b7719c23",
    "11c8a58e1a2b8d7cd8d4d27b03920a0cea32d2141905e644ed402dce74e73f6f588409232b83a472ffdda82ac9352136f9534df1694058321cff75fa158e5611b91324d2ebfbfc5c01b169cfb068bf1fad0ce9a553003c06c93f9a10c4d6cf7580de6d35ebb55ec0323e85b3d217c0e1f9c16f6d87dfda3f315d244c22c798292bd38df70cb48d7a6c0c96d0151b72315c98edee462f8ded17795abded3daeb8f0dd35892041ba2fba3f2da6bbfee4fbf1d",
    "38bb5499fc65e57de197b6e979239e0695c7ea15683a831722c2a49d8b363a7f7d3068ca30fe1e79b7b0f988025bf3567bb331e69ef25ecf33fd8e34c3026e44f725534bb3d0dba83b8e98299cecee91fa669de3249715e4ed3b9816df20ecca8fa5f6f2e3e9d00127bfec3a04d533dc8c0cafa19a9f0385293e6440cc4b3351d4c249fa8c148f52cfdbaab089f608b43f6455a3f4fcdc911f5bc079c5ffed246c846f6200831035d9cdf136bb52a0ef61efc2713d6201372c9",
    "29bd0c0aae065ab6bfce7ded6148b92e4fffc063d468a1eb727879631f9783b1bf0b55c54fef0e786544f829956cf9c818e9fc1f3cc56f65a317d9b088b2049feda6e97ce2fd8f3cefff7c8c2f50774c31a18b6f7db279aa0590091da9b4b779fe97824e8ff3d6e8a43c84324e4c925f623be4e07f60b35ef7365231d667808082c30c2f71043866ec433b19d638c86f3b1477fcbe9b2be6062f4411d4ddd1277fc7312efb7afb9cf8985eff1",
    "dfba8a15b1ee9e81f07bfd5f1e05f5022e068fec087e0f43cc1791c6ca92dc0370231efdd1ef1186cfdee874288d20eb7725e79be82170fad93f0bed813841814beef30cbf34e3b61532324e92fba0cbc1b1ecacae7e273b5639663ebdcf01ff9384c1129b85a0c6bdede478d15c460c0ab6ec6e2fb662a0037254066f96ea8df91cc1f63d6ba024d99cfa58dd47b592ac6016e0f8a08e91876e615d9356fc4ada0a5da69a4ef286e97f630441e7feff78ea0d7",
    "c916394e5e741169a6ee00303fb47d685789550ebf1fa4f5bc4c937ecab07ab0edc672b35d1eb4657052d7221a8440c6f45af2667a16e0a770e626c28d7f4593f78125584ed0c040616c5cca1a2271cd5ffa65aec77771df7df6ebfd74294d1dc06d4bf0fc4ac235b664bdb846aed9c19522470e70af4e93338faf569720682ff5ae21bbcf87412a76a821288de03227fc29ccec5dcf37374bc8d41345d11764e2f2a4c38233893e6f640990bfdb95304e45361d0d5b4e5e4f",
)
_DEEP = None


def is_prime(n):
    """Deterministic for n < 2**62. Caller has removed factors below 1000,
    except that n below 1000 is answered from the small-prime table."""
    if n < 1000:
        return n in SMALL_SET
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 1152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = BASES
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def _rho_until(n, y, r, r_max, c):
    """Pollard-Brent rounds with block size r, doubling, while r <= r_max.

    Returns (g, y, r): g is a proper factor, or None if the rounds ran
    out (resume with the returned y and r), or 0 if this polynomial
    collapsed onto n itself and the caller should restart with another.
    """
    while r <= r_max:
        x = y
        for _ in range(r // 8):
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
        for _ in range(r % 8):
            y = (y * y + c) % n
        k = 0
        g = 1
        while k < r:
            ys = y
            q = 1
            steps = r - k
            if steps > 128:
                steps = 128
            # Two differences per modular multiply of the batch product,
            # unrolled four pairs at a time.
            for _ in range(steps // 8):
                y = (y * y + c) % n
                d1 = x - y
                y = (y * y + c) % n
                q = q * d1 * (x - y) % n
                y = (y * y + c) % n
                d1 = x - y
                y = (y * y + c) % n
                q = q * d1 * (x - y) % n
                y = (y * y + c) % n
                d1 = x - y
                y = (y * y + c) % n
                q = q * d1 * (x - y) % n
                y = (y * y + c) % n
                d1 = x - y
                y = (y * y + c) % n
                q = q * d1 * (x - y) % n
            for _ in range((steps % 8) // 2):
                y = (y * y + c) % n
                d1 = x - y
                y = (y * y + c) % n
                q = q * d1 * (x - y) % n
            if steps & 1:
                y = (y * y + c) % n
                q = q * (x - y) % n
            g = gcd(q, n)
            if g > 1:
                break
            k += 128
        if g > 1:
            if g == n:
                while True:
                    ys = (ys * ys + c) % n
                    g = gcd(x - ys, n)
                    if g > 1:
                        break
                if g == n:
                    return 0, y, r
            return g, y, r
        r <<= 1
    return None, y, r


def _pm1_until(n, a, stage, stage_max):
    """Advance Pollard p-1 (base 2 residue a) through stage_max.

    Returns (g, a, stage): g a proper factor, or None if the stages ran
    out, or 0 if a reached 1 mod n (both factors are smooth at this
    bound, so further stages cannot separate them).
    """
    global _PM1
    if _PM1 is None:
        _PM1 = [int(h, 16) for h in _PM1_HEX]
    while stage < stage_max:
        stage += 1
        a = pow(a, _PM1[stage], n)
        g = gcd(a - 1, n)
        if g == n:
            return 0, a, stage
        if g > 1:
            return g, a, stage
    return None, a, stage


def _split(n):
    """One proper factor of composite n.

    Brent rho does the bulk. If it survives the early rounds the
    smallest factor is probably large, so Pollard p-1 stages (whose
    exponentiation runs in C) get a chance to crack it cheaply before
    rho resumes; the schedule was tuned on synthetic semiprimes.
    """
    y = 2
    r = 1
    c = 1
    a = 2
    stage = -1
    # (rho block cap, p-1 stage cap) phases; last phase is rho alone.
    phases = ((256, 2), (2048, 4), (1 << 62, -1))
    i = 0
    while True:
        r_max, stage_max = phases[i]
        g, y, r = _rho_until(n, y, r, r_max, c)
        if g:
            return g
        if g == 0:
            # Polynomial collapsed; restart rho with a new one.
            c += 2
            y = 2
            r = 1
            i = 0
            continue
        if stage_max >= 0 and stage < stage_max:
            g, a, stage = _pm1_until(n, a, stage, stage_max)
            if g:
                return g
            if g == 0:
                stage = 99
        i += 1


def _deep_extract(n, out):
    """Pull out prime factors in [1000, 10000) via chunk gcds."""
    global _DEEP
    if _DEEP is None:
        _DEEP = [int(h, 16) for h in _DEEP_HEX]
    for i, chunk in enumerate(_DEEP):
        g = gcd(n, chunk)
        lo = 1000 + 1000 * i
        while g > 1:
            if g < lo * lo:
                # Two factors from this chunk would multiply to at
                # least lo*lo, so g is a single prime.
                p = g
            else:
                # g's prime factors all lie in [lo, lo+1000), so the
                # first odd divisor of g in that range is one of them.
                for p in range(lo | 1, lo + 1000, 2):
                    if g % p == 0:
                        break
            while n % p == 0:
                out.append(p)
                n //= p
            while g % p == 0:
                g //= p
            if n == 1:
                return n
    return n


def _factor_into(n, out):
    """Factor n > 1, which has no prime factor below 1000, into out."""
    deep_done = False
    while True:
        if n < 1000000:
            # A composite here would need a factor below 1000.
            out.append(n)
            return
        if is_prime(n):
            out.append(n)
            return
        r = isqrt(n)
        if r * r == n:
            _factor_into(r, out)
            _factor_into(r, out)
            return
        if deep_done:
            break
        deep_done = True
        m = _deep_extract(n, out)
        if m == 1:
            return
        if m != n:
            n = m
            continue
        break
    d = _split(n)
    _factor_into(d, out)
    _factor_into(n // d, out)


def factor(n):
    out = []
    # One gcd against the product of the primes below 1000 finds every
    # small prime factor at once; only those primes need trial division.
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        for p in SMALL:
            if p * p > g:
                # The rest of g is a single prime factor.
                while n % g == 0:
                    out.append(g)
                    n //= g
                break
            if g % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
                while g % p == 0:
                    g //= p
                if g == 1:
                    break
    if n > 1:
        _factor_into(n, out)
    out.sort()
    return out


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = [name for name in os.listdir(in_dir) if name.endswith(".in")]
    names.sort()
    name = names[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    numbers = [int(tok) for tok in data[1:1 + count]]
    cache = {}
    lines = []
    for n in numbers:
        line = cache.get(n)
        if line is None:
            line = " ".join(map(str, factor(n)))
            cache[n] = line
        lines.append(line)
    os.makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")


if __name__ == "__main__":
    main()
