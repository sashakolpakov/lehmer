"""Verify one short orbit for K = 4 using Python integer arithmetic."""

from math import isqrt


N = 1279
P = (1 << N) - 1
X = int(
    "3485331314840404253504701793181630682681068672077663052259383010968558"
    "7266564685170972022552794580512629449596886019399848931168803278284778"
    "5696938912487929226035255698852581793185105800890835664609487351723538"
    "6448626798782193123994999939026550073693538184495832023970022269405093"
    "3181579276320223629912495471458897676444332726443654443547480918575302"
    "99161204264697856693525235115833187"
)
XI = int(
    "1033423733430605392494670114718558477685598896816440894646615193075324"
    "6478087828276286675402780261598711370652622358295373397151173172925701"
    "4034155283755602569026363253793060550225741003115997324832653053867669"
    "2761621385087978632076956097542729578846271929622665943696925438411327"
    "3935395917362758573979297884848528543255937854946344726648944272366535"
    "022850175295224511258232106239034223"
)


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def check_prime():
    require(all(N % j for j in range(2, isqrt(N) + 1)), "exponent")
    value = 4
    for _ in range(N - 2):
        value = (value * value - 2) % P
    require(value == 0, "Lucas-Lehmer test")


def check_order():
    require(0 < X < P and 0 < XI < P, "residue range")
    bound = 2 * N**2
    width = isqrt(bound) + 1
    # For 1 <= r <= bound write r = a*width - b with 0 <= b < width.
    small = set()
    value = 1
    for _ in range(width):
        small.add(value)
        value = value * X % P
    stride = value
    for _ in range((bound + width - 1) // width):
        require(value not in small, "small multiplicative order")
        value = value * stride % P


def orbit():
    value = XI
    samples = []
    for _ in range(4 * N):
        samples.append(value if 2 * value < P else value - P)
        value = value * X % P
    return samples


def check_recurrence(samples):
    # Independent first ten rows, using fraction-free integer elimination.
    matrix = [samples[i:i + 10] for i in range(10)]
    denominator = 1
    for j in range(10):
        pivot = next((i for i in range(j, 10) if matrix[i][j]), None)
        require(pivot is not None, "singular Hankel minor")
        matrix[pivot], matrix[j] = matrix[j], matrix[pivot]
        for i in range(j + 1, 10):
            for col in range(j + 1, 10):
                numerator = (matrix[j][j] * matrix[i][col]
                             - matrix[i][j] * matrix[j][col])
                matrix[i][col], remainder = divmod(numerator, denominator)
                require(remainder == 0, "inexact elimination")
        denominator = matrix[j][j]
    # Coefficients are in increasing order, starting with the constant.
    relation = (1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1)
    for i in range(len(samples) - 10):
        require(sum(a * samples[i + j] for j, a in enumerate(relation)) == 0,
                "incorrect recurrence")
    require(sum(a * pow(X, j, P) for j, a in enumerate(relation)) % P == 0,
            "incorrect reduction")


def main():
    check_prime()
    check_order()
    samples = orbit()
    energy = sum(v * v for v in samples)
    require(4 * energy < P**2, "orbit reaches threshold")
    require(2888 * P**2 < 10**6 * energy < 2889 * P**2, "energy enclosure")
    check_recurrence(samples)
    print(f"Prime confirmed, order exceeds {2 * N**2}, length {len(samples)}")
    print("0.002888 < normalized squared length < 0.002889")
    print("First Hankel dependence has degree ten and K = 4 fails")


if __name__ == "__main__":
    main()
