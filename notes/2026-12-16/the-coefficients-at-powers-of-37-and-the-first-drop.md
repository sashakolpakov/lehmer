# The coefficients at powers of 37 and the first drop

Let $`G_m`$ be the minimum of $`2^{\deg P}\|P^{[m]}\|_1`$ over minimal polynomials of nontorsion algebraic units. The roots of $`P^{[m]}`$ are the $`m`$th powers of the roots of $`P`$, counted with multiplicity, and the norm is the sum of absolute coefficients. Form the integer bits and the Lambert series

~~~math
 c_d=(G_{64d^6}/1024)\bmod 2,\qquad
 L(q)=\frac54+\sum_{d\ge1}d c_d\frac{q^d}{1-q^d},\qquad
 a_n=[q^n]L=\sum_{d\mid n}d c_d\quad(n\ge1).
~~~

The arithmetic reduction supplies two alternatives. If the degree-ten benchmark is minimal, then $`c_d=\mathbf1_{31\nmid d}`$ and $`L=E=(31E_2(31z)-E_2(z))/24`$. If a smaller measure exists, the degree-ten benchmark suffers a first dyadic drop and the support of $`c_d`$ is finite. Here $`q=e^{2\pi iz}`$ and $`E_2`$ is the normalized weight-two Eisenstein series. [Arithmetic reduction and divisor closure](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#a-divisibility-property-that-survives-minimization) · [Finite support after a drop](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

**Theorem.** Let $`F`$ be any rational holomorphic weight-two form of trivial character on $`\Gamma_0(31)`$ whose positive-index coefficients lie in $`\mathbb Z_{(2)}`$ and whose coefficient at $`q`$ is one. Write $`b_j(F)=[q^{37^j}]F`$, including $`b_0(F)=1`$. For any distinct nonnegative exponents $`i,j`$,

~~~math
            v_2(b_i(F)-b_j(F))=v_2(i-j).
~~~

Consequently, for every $`s\ge1`$ the readings $`b_j(F)\bmod 2^s`$ take every residue exactly once in any block of $`2^s`$ consecutive exponents. The constant Fourier coefficient of $`F`$ is unrestricted, so the benchmark $`E`$ itself qualifies.

Under persistence, $`F=E`$ matches all the actual readings $`a_{37^j}`$. Following a first drop there is a single exponent $`J`$, independent of precision, such that **every** eligible $`F`$ matches exactly one actual reading modulo $`2^s`$ in **every** block of $`2^s`$ consecutive exponents starting at or beyond $`J`$. Indeed the divisor formula gives $`a_{37^j}=\sum_{i=0}^j37^ic_{37^i}`$, which becomes a fixed integer once its finite support is exhausted.

Thus proving two matches within each of some sequence of blocks whose starting exponents tend to infinity would exclude a first drop. The form and precision may both vary between blocks. Even a matching fraction of $`2/2^s`$ suffices in these blocks. A requirement of one match per block also holds after a drop.

## The Hecke identity and its lift through every binary precision

The weight-two space has one Eisenstein line and two Galois-conjugate cusp eigenforms. At primes 5 and 37 the two cusp eigenforms have the same respective eigenvalues $`1,-2`$. The Eisenstein eigenvalues are $`6,38`$. Evaluation on these three eigenforms gives the identity on the whole space

~~~math
                        T_{37}=8T_5-10I.
~~~

Both good-prime operators preserve the module of forms with 2-integral positive-index coefficients by the formula $`[q^n]T_p F=[q^{pn}]F+p[q^{n/p}]F`$, where a noninteger index contributes zero. It follows that $`T_{37}\equiv 2I\bmod4`$ on this module. [Level-31 newform space and Fourier coefficients through 99](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/31/2/a/a/) · [Weight-two dimensions](https://wstein.org/books/modform/weight_two.html) · [Hecke operators and their recurrence](https://public.websites.umich.edu/asnowden/teaching/2013/679/L16.html)

On two copies of this module put

~~~math
 C=\begin{pmatrix}T_{37}&-37I\\I&0\end{pmatrix},\qquad
 C_0=\begin{pmatrix}2I&-I\\I&0\end{pmatrix},\qquad N=C_0-I.
~~~

Then $`C\equiv C_0\bmod 4`$ and $`N^2=0`$. We claim that for every $`h\ge0`$,

~~~math
             C^{2^h}\equiv I+2^h N\pmod{2^{h+1}}.                 \tag{1}
~~~

The cases $`h=0,1`$ follow by reducing $`C\equiv I+N\bmod4`$ and squaring. Write $`C^2=I+2D`$ with $`D\equiv N\bmod2`$. Because $`D^2\equiv0\bmod2`$, another squaring proves (1) at $`h=2`$. Each subsequent squaring doubles the linear term and makes all quadratic terms divisible by $`2^{h+2}`$.

The first component of $`C^j(F,0)`$ is $`T_{37^j}F`$ by the prime-power Hecke recurrence, and its coefficient at $`q`$ equals $`b_j(F)`$. Modulo two we have $`NC^j=N(I+N)^j=N`$, and $`N(F,0)=(F,F)`$. Applying (1) and reading that first coefficient gives

~~~math
             b_{j+2^h}(F)-b_j(F)\equiv2^h\pmod{2^{h+1}}.
~~~

If $`i-j`$ is an odd multiple of $`2^h`$, summing this congruence over that many steps proves the valuation formula. Two distinct exponents in a block of length $`2^s`$ differ by an integer of valuation below $`s`$. Their readings are therefore distinct modulo $`2^s`$, and counting the residues proves the block assertion.

## A positive measure threshold

For any fixed $`0<\lambda<\log 2`$ one can replace the bits by

~~~math
        c_d=\mathbf1_{31\nmid d}\,\mathbf1_{G_{d^2}\ge e^{\lambda d^2}}.
~~~

If every nontorsion unit has log Mahler measure at least $`\lambda`$, the score lower bound $`2^{\deg P} M(P)^m\le2^{\deg P}\|P^{[m]}\|_1`$ makes this the full selector and $`F=E`$ again matches every reading. If a particular unit has log measure below $`\lambda`$, the upper score bound $`2^{\deg P}\|P^{[m]}\|_1\le 4^{\deg P}M(P)^m`$ makes the selector finite. The same one-match result then holds, with the start of the constant tail allowed to depend on $`\lambda`$. Thus the two-match condition for even one positive threshold would prove a positive uniform gap. Establishing it from the unrestricted score minimum remains open. [Score bounds and square-width selector](one-fourier-coefficient-modulo-three-detects-the-first-drop.md#the-first-and-last-simultaneous-evens)
