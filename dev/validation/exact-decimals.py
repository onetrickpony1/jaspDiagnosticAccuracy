# Writes tests/testthat/exactDecimals.csv: doubles (as hex, exact on every platform) with the fields of their
# exact decimal value and of their shortest round-trip decimal, as .rocDecimal and .rocShortestDecimal give them.
# The exact value comes from decimal.Decimal(x), the shortest decimal from repr(x) (Python's repr is the
# shortest decimal that reads back, the closest one when several are as short, as JavaScript's String(x)).
# Run from the repository root: python3 dev/validation/exact-decimals.py
import csv, decimal, math, random, struct

random.seed(20261203)
decimal.getcontext().prec = 2000


def bits(b):
    return struct.unpack('<d', struct.pack('<Q', b))[0]


xs = [0.0, 9999.5, 1234.55, 0.1 + 0.2, 1e300, 5e-324, 3 * 5e-324, 1.7976931348623157e308, 2.0 ** -1022,
      2.675, 1.005, 0.1678137214472291, 1.0494900450045619, 2.0 ** -1017, 1e23, 2.0 ** 53 + 2, 12345.5, 1.0045]
for _ in range(250):                       # random bit patterns over all finite doubles
    x = bits(random.getrandbits(64))
    if math.isfinite(x):
        xs.append(x)
for _ in range(60):                        # subnormals
    xs.append(bits(random.randint(1, (1 << 52) - 1)))
for e in random.sample(range(-1074, 1024), 120):   # powers of 2 and their neighbours
    p = 2.0 ** e
    xs += [p, math.nextafter(p, 0), math.nextafter(p, math.inf)]
for k in random.sample(range(-307, 309), 60):      # near powers of 10
    t = float(f"1e{k}")
    xs += [t, math.nextafter(t, 0), math.nextafter(t, math.inf), float(f"9.5e{k}"), float(f"4.5e{k}")]
for _ in range(150):                       # short decimals (exact ties at some number of digits)
    d = random.randint(1, 17)
    xs.append(float(str(random.randint(10 ** (d - 1), 10 ** d - 1)) + "e" + str(random.randint(-30, 30))))
for i in range(1, 40):
    xs += [i + 0.5, i / 8, 1 + i * 1e-12, 1 + i * 1e-15]
for _ in range(100):
    xs.append(random.gauss(0, 1) * 10 ** random.uniform(-300, 300))
xs = [-x if random.random() < 0.2 else x for x in xs if math.isfinite(x)]


def fields(digits, exp):
    padded = digits + '0' * 16
    return exp, int(padded[:15]), int(padded[15]), any(c != '0' for c in digits[15:])


def exact(x):
    if x == 0:
        return 0, 0, 0, False
    t = decimal.Decimal(abs(x)).as_tuple()
    d = ''.join(map(str, t.digits))
    return fields(d.lstrip('0'), t.exponent + len(d) - 1)


def shortest(x):
    if x == 0:
        return 0, 0, 0, False
    t = decimal.Decimal(repr(abs(x))).normalize().as_tuple()
    d = ''.join(map(str, t.digits))
    return fields(d, t.exponent + len(d) - 1)


with open('tests/testthat/exactDecimals.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['hex', 'sign', 'exactExp', 'exactHead', 'exactFollowing', 'exactTail',
                'shortestExp', 'shortestHead', 'shortestFollowing', 'shortestTail'])
    for x in xs:
        s = 0 if x == 0 else (1 if x > 0 else -1)
        e, s1 = exact(x), shortest(x)
        w.writerow([x.hex(), s, e[0], e[1], e[2], 'TRUE' if e[3] else 'FALSE',
                    s1[0], s1[1], s1[2], 'TRUE' if s1[3] else 'FALSE'])
print(len(xs), 'doubles')
