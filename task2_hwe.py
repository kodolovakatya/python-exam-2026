import sys


def count_genotypes(samples):
    n00 = 0
    n01 = 0
    n11 = 0

    for sample in samples:
        # GT может сопровождаться другими полями образца.
        genotype = sample.split(':')[0].replace('|', '/')
        if '.' in genotype:
            continue

        if genotype == '0/0':
            n00 += 1
        elif genotype == '0/1' or genotype == '1/0':
            n01 += 1
        elif genotype == '1/1':
            n11 += 1
        else:
            raise ValueError('Unexpected genotype: ' + genotype)

    return n00, n01, n11


def chi_square(n00, n01, n11):
    n = n00 + n01 + n11
    p = (n01 + 2 * n11) / (2 * n)
    q = 1 - p

    # Порядок генотипов в обоих списках: 0/0, 0/1, 1/1.
    observed = [n00, n01, n11]
    expected = [q ** 2 * n, 2 * p * q * n, p ** 2 * n]

    chi2 = 0.0
    for obs, exp in zip(observed, expected):
        if exp > 0:
            chi2 += (obs - exp) ** 2 / exp

    # Убираем малые погрешности float при сравнении и сортировке.
    return round(chi2, 12)


def get_score(result):
    return result[0]


def main(filename):
    results = []
    significant = 0

    with open(filename, 'r', encoding='utf-8') as file:
        for line in file:
            if not line.strip() or line.startswith('#'):
                continue

            fields = line.strip().split('\t')
            pos = int(fields[1])
            if fields[8].split(':')[0] != 'GT':
                continue

            n00, n01, n11 = count_genotypes(fields[9:])
            # Без определённых генотипов частоту аллеля вычислить нельзя.
            if n00 + n01 + n11 == 0:
                continue

            chi2 = chi_square(n00, n01, n11)
            if chi2 > 3.84:
                significant += 1
            results.append((chi2, pos))

    # При равенстве chi2 сохраняется порядок входного файла.
    results.sort(key=get_score, reverse=True)

    print('Variants with chi2 > 3.84:', significant)
    print('Top 5 POS:')
    for chi2, pos in results[:5]:
        print(pos)


if __name__ == '__main__':
    if len(sys.argv) == 2:
        main(sys.argv[1])
    else:
        print('Usage: python task2_hwe.py input.vcf')
