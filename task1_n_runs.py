import sys


def main(filename):
    name = None
    runs = 0
    total_n = 0
    longest = 0
    current = 0
    assembly_total = 0
    assembly_longest = 0

    print('scaffold\truns\ttotal_N\tlongest_run')

    with open(filename, 'r', encoding='utf-8') as file:
        for line in file:
            line = line.strip()
            if not line:
                continue

            if line.startswith('>'):
                # Выводим результат для предыдущего скаффолда.
                if name is not None:
                    print(name, runs, total_n, longest, sep='\t')

                name = line[1:].split()[0]
                runs = 0
                total_n = 0
                longest = 0
                current = 0
            else:
                # Перенос строки FASTA не прерывает прогон N.
                for base in line.upper():
                    if base == 'N':
                        if current == 0:
                            runs += 1
                        current += 1
                        total_n += 1
                        assembly_total += 1
                        longest = max(longest, current)
                        assembly_longest = max(assembly_longest, current)
                    else:
                        current = 0

    # После последнего скаффолда нет нового заголовка.
    if name is not None:
        print(name, runs, total_n, longest, sep='\t')

    print('Total N:', assembly_total)
    print('Longest N run:', assembly_longest)


if __name__ == '__main__':
    if len(sys.argv) == 2:
        main(sys.argv[1])
    else:
        print('Usage: python task1_n_runs.py input.fa')
