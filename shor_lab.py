from dataclasses import dataclass
from fractions import Fraction
from math import gcd, sqrt
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np

DEMO_BASES = {15: 2, 33: 5}
PUBLIC_EXPONENT = 3
SHOTS_PER_BASE = 40

# Representa uma carta cifrada enviada por Alice, contendo a chave pública e a mensagem
@dataclass(frozen=True)
class Letter:
    modulus: int
    exponent: int
    ciphertext: tuple[tuple[int, ...], ...]


# ========== Parte 1 - Codificando mensagem ========== #

# Calcula número de dígitos na base N para representar um byte
def block_size(modulus):
    width = 1
    
    while modulus**width < 256:
        width += 1
        
    return width

# Converte um byte para uma lista de dígitos na base N
def convert_byte_to_bases(byte, modulus, width):

    digits = [0] * width
    valor_restante = byte
    
    for i in reversed(range(width)):
        valor_restante, digits[i] = divmod(valor_restante, modulus)

    return digits

# Aplica a cifra RSA a cada dígito individualmente
def encrypt_digits(digits, exponent, modulus):
    
    # Em cada entrada, elevamos ao expoente e tiramos o módulo
    return tuple(pow(digit, exponent, modulus) for digit in digits)

# Recebe uma mensagem e codifica 
def send_message(text, modulus):

    # Valor fora do escopo dos testes
    if modulus not in DEMO_BASES:
        raise ValueError("Escolha entre N igual a 15 ou 33")
    
    w = block_size(modulus)
    blocks = []
    
    # Codifica caractere por caractere
    for byte in text.encode("utf-8"):
        
        # Converte o Byte
        digits = convert_byte_to_bases(byte, modulus, w)
        
        # Criptografa o Byte
        encrypted_block = encrypt_digits(digits, PUBLIC_EXPONENT, modulus)
        
        # Adiciona o resultado ao array
        blocks.append(encrypted_block)

    return Letter(modulus, PUBLIC_EXPONENT, tuple(blocks))


# ========== Parte 2 - Decodificar a mensagem ========== #

# Calcula os expoente privado e a função totiente de Euler
def compute_private_key(fatores, expoente_publico, modulo):
    p, q = fatores
    
    # Fatores inválidos
    if p <= 1 or q <= 1 or p * q != modulo:
        raise ValueError("Os fatores fornecidos são inválidos para este módulo.")
    
    totient = (p - 1) * (q - 1)
    expoente_privado = pow(expoente_publico, -1, totient)

    return totient, expoente_privado

# Aplica a fórmula m = c^d mod N para um único dígito
def decrypt_digits(digito_cifrado, expoente_privado, modulo):
    return pow(digito_cifrado, expoente_privado, modulo)

# Descriptografa um bloco inteiro e remonta o valor do byte original
def remontar_byte(bloco_cifrado, expoente_privado, modulo):
    byte_reconstruido = 0

    for digito_cifrado in bloco_cifrado:
        digito = decrypt_digits(digito_cifrado, expoente_privado, modulo)

        # Desfazendo a conversão da base N
        byte_reconstruido = byte_reconstruido * modulo + digito

    return byte_reconstruido

# Decodifica a mensagem
def open_message(letter, factors):

    # Calcula as chaves
    totient, expoente_privado = compute_private_key(factors, letter.exponent, letter.modulus)
    
    # Descriptografa e remonta cada bloco
    plaintext_bytes = bytearray()
    for bloco in letter.ciphertext:
        byte = remontar_byte(bloco, expoente_privado, letter.modulus)
        plaintext_bytes.append(byte)

    texto_final = plaintext_bytes.decode("utf-8")

    return totient, expoente_privado, texto_final


# ========== Parte 3 - Parte bruta ========== #

# Aplica a porta Hadamard a um qubit específico do registro de contagem.
def hadamard(state, rows, bit):

    # Isola o bit do qubit alvo
    mask = 1 << bit
    
    # Separa os índices onde o qubit é 0 e onde ele é 1
    zero_rows = rows[(rows & mask) == 0]
    one_rows = zero_rows | mask # Inverte o bit para achar o par
    
    # Pega as amplitudes antes de alterá-las
    u, v = state[zero_rows], state[one_rows]
    
    # Aplica a fórmula da matriz de Hadamard
    state[zero_rows] = (u + v) / sqrt(2)
    state[one_rows] = (u - v) / sqrt(2)

# Valida os parâmetros e retorna a quantidade de bits para cada registro.
def validate_calculate_bits(modulus, base, counting_bits):
    
    # Validação 
    if modulus not in DEMO_BASES:
        raise ValueError("Chave inválida")
    if not 1 < base < modulus or gcd(base, modulus) != 1:
        raise ValueError("Multiplicação modular exige coprimo com N entre 1 e N")
    
    default_bits = (modulus**2 - 1).bit_length()
    
    if counting_bits is None:
        counting_bits = default_bits
    elif not 1 <= counting_bits <= default_bits:
        raise ValueError(f"Escolha entre 1 e {default_bits} qubits")
        
    work_bits = (modulus - 1).bit_length()
    
    return counting_bits, work_bits

# Cria a matriz do estado quântico e o array de índices das linhas.
def create_initial_state(counting_bits, work_bits):

    state = np.zeros((1 << counting_bits, 1 << work_bits), dtype=complex)
    state[0, 1] = 1  # Estado |0> |1>
    rows = np.arange(state.shape[0])

    return state, rows

# Aplica a porta Hadamard em todos os qubits de contagem.
def apply_superposition(state, rows, counting_bits):

    for bit in range(counting_bits):
        hadamard(state, rows, bit)

# Aplica as multiplicações modulares controladas para calcular base^x mod N.
def apply_modular_exponential(state, rows, counting_bits, modulus, base):

    residues = np.arange(modulus)
    
    for bit in range(counting_bits):
        multiplier = pow(base, 1 << bit, modulus)
        
        destination = np.arange(state.shape[1])
        destination[:modulus] = multiplier * residues % modulus
        
        active = rows[(rows & (1 << bit)) != 0]
        
        # Move column w to multiplier*w mod N; unused labels w >= N stay fixed.
        state[np.ix_(active, destination)] = state[active]

# Prepara sum_x |x>|base^x mod N>/sqrt(Q) usando permutações controladas.
def modular_state(modulus, base, *, counting_bits=None):
    
    # Validação e cálculo de recursos
    counting_bits, work_bits = validate_calculate_bits(modulus, base, counting_bits)
    
    # Criação do estado |0>|1> e do array de linhas
    state, rows = create_initial_state(counting_bits, work_bits)
    
    # Passo 1: Hadamard para criar superposição uniforme
    apply_superposition(state, rows, counting_bits)
    
    # Passo 2: Entrelaçamento usando exponenciação modular
    apply_modular_exponential(state, rows, counting_bits, modulus, base)
    
    return state


# ========== Parte 4 - Transformada Quântica de Fourier Inversa (IQFT) ========== #

def Invert_order_bits(state, rows, bits):
    """
    Aplica portas SWAP para inverter a ordem dos bits do registro de contagem.
    No hardware quântico, a QFT inverte a ordem dos qubits, então precisamos desfazer isso.
    """
    for low in range(bits // 2):
        high = bits - 1 - low
        
        # Cria as máscaras para isolar os bits nas posições 'low' e 'high'
        low_mask, high_mask = 1 << low, 1 << high
        
        # Encontra os estados (linhas) onde o bit 'low' é 0 e o bit 'high' é 1
        first = rows[((rows & low_mask) == 0) & ((rows & high_mask) != 0)]
        
        # Encontra o par exato (onde o bit 'low' é 1 e o 'high' é 0) usando XOR
        second = first ^ (low_mask | high_mask)
        
        # Troca as amplitudes (SWAP)
        state[first], state[second] = state[second], state[first]

def apply_phase_rotations_hadamard(state, rows, bits):
    """
    Aplica as rotações de fase controladas (interferência) e as portas Hadamard.
    O ângulo de fase é negativo porque esta é a Transformada Inversa.
    """
    for target in range(bits):

        # Para cada qubit alvo, aplica rotações controladas por todos os qubits anteriores
        for control in range(target):
            # Máscara que representa os bits de controle E alvo estando em 1
            both = (1 << control) | (1 << target)
            
            # Calcula o ângulo de rotação (negativo para a QFT inversa)
            angle = -np.pi / (1 << (target - control))
            
            # Aplica a rotação de fase apenas nos estados onde ambos os bits são 1
            state[(rows & both) == both] *= np.exp(1j * angle)
            
        # Após as rotações, aplica Hadamard no qubit alvo
        hadamard(state, rows, target)

# IQFT
def inverse_qft(state):
    
    # Obtém os índices de todas as linhas (estados de x)
    rows = np.arange(state.shape[0])
    
    # Calcula o número de qubits no registro de contagem
    bits = (state.shape[0] - 1).bit_length()
    
    # Passo 1 do Circuito: Inverter os bits (SWAP gates)
    Invert_order_bits(state, rows, bits)
    
    # Passo 2 do Circuito: Rotações de fase e Hadamards
    apply_phase_rotations_hadamard(state, rows, bits)

def phase_probabilities(modulus, base, *, counting_bits=None):
    """ 
    Simula o circuito quântico e retorna a distribuição 
    de probabilidade dos picos de interferência.
    """
    # Prepara o estado quântico (calcula a^x mod N para todos os x)
    state = modular_state(modulus, base, counting_bits=counting_bits)
    
    # Aplica a Transformada de Fourier Inversa (cria os picos de interferência)
    inverse_qft(state)
    
    # Calcula a probabilidade de cada medição possível.
    probabilities = (np.abs(state) ** 2).sum(axis=1)

    # Normaliza o array para que a soma das probabilidades seja exatametne 1
    return probabilities / probabilities.sum() 


# ========== Parte 5 - Fatoração da chave pública ========== #

# Frações Contínuas
def convergents(numerator, denominator, bound):

    prev_num, num = 0, 1
    prev_den, den = 1, 0
    
    # Algoritmo de Euclides para frações contínuas
    while denominator:
        term, remainder = divmod(numerator, denominator)
        
        # Calcula o próximo numerador e denominador
        prev_num, num = num, term * num + prev_num
        prev_den, den = den, term * den + prev_den
        
        # Condição de parada: Denominador deve ser menor que N
        if den >= bound:
            break
        
        # Retorna a fração atual
        yield Fraction(num, den)
        
        # Prepara as variáveis para a próxima rodada de Euclides
        numerator, denominator = denominator, remainder

"""
Encontra os fatores primos do denominador encontrado na função anterior.
Assim calculamos o período r. Exemplo, se o denominador for 10, este
tem fatores 2 e 5. Testamos 10/2 = 5, 10/5 = 2. Se nenhum deles for
período, significa que 10 é! 
"""
# Encontra fatores primos distintos (Do denominador candidato)
def prime_divisors(value):
    
    divisor = 2
    
    # Testamos até a raiz quadrada
    while divisor * divisor <= value:
        
        # Divisão exata, temos um fator primo
        if value % divisor == 0:
            yield divisor
            
            # Dividimos o valor pelo divisor até eliminar esse divisor
            while value % divisor == 0:
                value //= divisor
    
        divisor += 1

    if value > 1:
        yield value


# Caixa para guardar o resultado de uma medição
@dataclass(frozen=True)
class Shot:
    outcome: int
    grid_size: int
    fractions: tuple[Fraction, ...]
    order: int | None

# Usa apenas um y observado, o tamanho do grid e os dados públicos para achar o período.
def interpret_measurement(outcome, grid_size, modulus, base):

    tested = []
    
    # Gera frações aproximadas (ex: 1/2, 1/10) a partir da medição (ex: y/Q)
    for fraction in convergents(outcome, grid_size, modulus):
        tested.append(fraction)
        candidate = fraction.denominator
        
        # Testa o denominador da fração como candidato a período.
        # Se base^candidato mod N != 1, essa fração não serve. Pula para a próxima.
        if pow(base, candidate, modulus) != 1:
            continue

        # O expoente verificado pode ser um múltiplo do período real
        order = candidate
        
        # Testa todos os divisores do candidato a procura de um período menor
        for prime in prime_divisors(candidate):
            while order % prime == 0 and pow(base, order // prime, modulus) == 1:
                order //= prime
        
        # Retorna a medição com o período verificado e minimizado.
        return Shot(outcome, grid_size, tuple(tested), order)
    
    # Se nenhuma fração contínua funcionou, medição inconclusivo
    return Shot(outcome, grid_size, tuple(tested), None)

# Simula um copalso quântico sorteando um resultado e interpreta ele
def measure(probabilities, modulus, base, rng):
    
    # Sorteia um índice y baseado nas probabilidades (os picos do gráfico)
    outcome = int(rng.choice(len(probabilities), p=probabilities))

    # Interpreta o resultado sorteado para tentar extrair o período
    return interpret_measurement(outcome, len(probabilities), modulus, base)

# Calcula os fatores de N = pq
def factors_from_order(modulus, base, order):
    
    # Ordem deve ser par
    if order % 2:
        return None

    root = pow(base, order // 2, modulus)
    if root in (1, modulus - 1):
        return None
    
    # Calcula os fatores
    p = gcd(root - 1, modulus)
    q = gcd(root + 1, modulus)

    # Checa se os fatores são válidos
    if 1 < p < modulus and p * q == modulus:
        return tuple(sorted((p, q)))

    return None


# ========== Parte 6 - Funções de exibição ========== #

# Função de exibição
def describe_shot(shot):
    
    # Frações 
    fractions = ", ".join(f"{f.numerator}/{f.denominator}" for f in shot.fractions)
    
    # Exibe a ordem encontrada (Caso tenha sido)
    result = "take another measurement" if shot.order is None else f"verified order r = {shot.order}"

    return f"y/Q = {shot.outcome}/{shot.grid_size}  |  convergents {fractions}  |  {result}"

def exhibt_graph(probabilities, N, a):
    Q = len(probabilities)
    y = np.arange(Q)

    # Configura a figura do gráfico e ajusta o layout
    fig, ax = plt.subplots(figsize=(9, 3.1), layout="constrained")

    # Desenha os picos de probabilidade
    ax.vlines(y, 0, probabilities, color="#14645e", linewidth=1.5)

    # Títulos, rótulos e limites visuais do gráfico
    ax.set(xlabel="Measured integer y", 
        ylabel="Probability",
        title=f"Counting register for N = {N}, a = {a}, Q = {Q}",
        xlim=(-0.015 * Q, Q), 
        ylim=(0, probabilities.max() * 1.12)
    )

    # Transforma o eixo Y em porcentagem
    ax.yaxis.set_major_formatter(PercentFormatter(xmax=1))

    # Estética do gráfico (Remove barra superior e direita, e adiciona grid)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", alpha=0.18)

    plt.show()