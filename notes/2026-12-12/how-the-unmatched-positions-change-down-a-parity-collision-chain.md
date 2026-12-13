# How the unmatched positions change down a parity collision chain

Let $x_j=x^{2^j}$ in the prime field. At each $0\le j<k$ let $G_j$ be the signed difference of two binary words at $x_j$ with unequal even-position contributions. Shift the first nonzero exponent to zero and make the leading coefficient positive. Write $s_j=\deg G_j$ and $`w_j=\|G_j\|_1`$, the number of unmatched positions. Assume the hypotheses of the finite parity-chain theorem, including the missing residue at $x_k$. Its conclusion supplies a nontorsion unit $\alpha$ and the common degree $d$ of all $\alpha^{2^j}$ for $0\le j\le k$, with $M(\alpha)^{2^k}<2$. All conclusions below also hold directly for such a native chain when the parity differences are nonzero at these algebraic values. [Finite chain and its lifting hypotheses](when-a-short-binary-collision-forces-coverage-at-a-power.md#using-parity-alone-at-consecutive-squarings)

Let $Q_j$ be the monic minimal polynomial of $\alpha^{2^j}$. One can choose $\alpha$ so that $Q_j\mid G_j$ for every $j<k$ in the finite-field theorem. Indeed choose the marked square-root factors in its downward induction. For the chosen factor $Q_j$ at $x_j$, a nonzero resultant with $G_j$ would be divisible by $p$ and have modulus at most $w_j^d M(Q_j)^{s_j}<p$ by the stated lifting hypothesis. This gives divisibility by the actual marked factor at each step. Start with any root of $Q_0$ and raise to the indicated powers. A nonzero modular lane stays nonzero at the native root, since a native zero would reduce to zero at the marked root.

## How many levels can have a small number of unmatched positions

For every $W\ge2$,
```math
       \#\{0\le j\lt k:w_j\le W\}
                      \le \exp(C W^5\ln(2W))                            \tag{1}
```
with an absolute constant $C$. This count permits arbitrarily long spans and arbitrarily large weights at the other levels. In particular for large $k$ at least half the levels have $w_j\ge c(\ln k/\ln\ln k)^{1/5}$. The same lower bound times $ck$ applies to the sum of all weights.

To prove this, partition each algebraically vanishing signed sum into inclusion-minimal zero subsums with their original signs. At least one such subsum crosses parity, since vanishing of the even part in every subsum would contradict the observed unequal contributions. In the mixed subsum a proper parity class cannot itself vanish. Write the subsum as a signed polynomial and put its smallest exponent at zero. Its positive exponent gcd is odd. On substituting $T^{2^j}$ it becomes a normalized minimal vanishing pattern at $\alpha$ whose exponent gcd has two-adic valuation exactly $j$. Thus all selected levels supply distinct patterns at the **same** nontorsion unit. The uniform bound on such patterns up to arity $W$ follows from the nondegenerate unit-equation theorem by dividing by the constant summand. The remaining powers, including signs, form a tuple in a multiplicative subgroup of rank at most $W-1$. The earlier pattern count gives the right side of (1). [Normalized sparse patterns and the explicit bound](../2026-12-09/slow-binary-multipliers-without-sparse-relations-of-any-native-width.md#choosing-powers-that-avoid-every-sparse-relation) · [Amoroso and Viada, Theorem 6.2](https://doi.org/10.1215/00127094-2009-056)

There is a converse obstruction to imposing a weight ceiling. Suppose Lehmer's conjecture fails. For every fixed $k$ and every prescribed $W$, there are genuine length-$`k`$ missing-residue chains at which **all** parity witnesses through the original $n$ positions at **every** level have weight greater than $W$. Indeed the small-unit construction in the preceding reference gives a power-stable unit $\alpha$ of arbitrarily small measure with no signed relation on at most $W$ distinct powers of any span. Choose $M(\alpha)^{2^k}<2$. Sparse exclusion persists at every power, and power stability plus the strict entropy inequality gives one fixed parity witness at each of the $k$ levels. On the completely split primes their nonzero partial sums persist and the terminal fixed digit allowance misses $p-o(p)$ residues, as in the chain converse. For each $j<k$, any word on the original $n$ sites of weight at most $W$ has nonzero native norm of absolute value at most $W^d M(\alpha^{2^j})^{n-1}<p$ for all sufficiently large primes, since $k,W,\alpha$ are fixed. This excludes every such modular witness simultaneously. The positive dyadic prime proportion may depend on $k,W$ and the unit. In particular the ceiling may be any prescribed function $W=W(k)$ before choosing the source. [Construction avoiding all bounded-arity relations](../2026-12-09/slow-binary-multipliers-without-sparse-relations-of-any-native-width.md#choosing-powers-that-avoid-every-sparse-relation)

## A bound using the orders seen modulo two

All the $Q_j$ have the same reduction modulo two. For each odd $v$ let $a_v$ be the number of **distinct** roots of that reduction of multiplicative order $v$ in the algebraic closure of the two-element field. Put $\phi=\varphi(v)$, $\delta_v=|\mathrm{disc}(\Phi_v)|^{1/\phi}$, and take $\delta_1=1$. At every level $j<k$ one has
```math
       (j+1)\frac{a_v}{\phi}
               \le \log_2 w_j+s_j\log_2(1+1/\delta_v).                 \tag{2}
```
If $\Phi_v\nmid G_j$, the second term can be omitted. With $t$ the exact multiplicity of $\Phi_v$ in $G_j$, it can instead be replaced by $\log_2\binom{s_j}{t}-t\log_2\delta_v$. In particular, suppose $v>1$, a residue root of order $v$ occurs, and $2$ is a primitive root modulo $v$. Then $a_v=\phi$. For every $j$ with $s_j\le B\delta_v$ the word needs at least $2^{j+1}e^{-B}$ unmatched positions. For odd prime $v$, $\delta_v=v/v^{1/(v-1)}$, so this range includes spans comparable to the prime. The conclusion covers words carrying cyclotomic factors of any multiplicity.

Here is the congruence behind (2). For all $i\ge0$ define $P_i(T)$ as the product over the original conjugates $z$ of $T-z^{2^i}$, with multiplicities even beyond the chain. Then
```math
                   P_{i+1}\equiv P_i\pmod{2^{i+1}}.                    \tag{3}
```
Indeed each signed characteristic coefficient is the trace of the $`2^i`$th power of an exterior power of the integral companion matrix of $Q_0$. The matricial Euler congruence applies to each such exterior power. Equivalently group the trace words by primitive cyclic period. A newly appearing orbit in the trace of the $`2^{i+1}`$th power has that full size. For an old orbit, its size times the difference of the two powers of its integer weight is divisible by $2^{i+1}$. On the chain $P_i=Q_i$. [Matricial Euler congruence and the local limit of the powers](../../solved-conjectures/research/lehmer-mahler-measure/powered-discriminants-and-spacing-of-integral-trace-iterates.md)

Let $P_\infty$ be the coefficientwise two-adic limit in (3). Each residue root $a$ lifts to a root of unity $[a]$ of the same odd order in the maximal unramified extension of $\mathbb Q_2$. These lifts, with their original multiplicities, are the roots of $P_\infty$. In a finite splitting field a unit divided by the lift of its residue is a principal unit. Its successive $`2^i`$th powers tend to one, while the residual powers return to their initial values along multiples of the residue degree. This identifies the limit. In particular $Q_j([a])\equiv0\bmod 2^{j+1}$, with valuation normalized by $v_2(2)=1$.

Set $H_j=G_j/\Phi_v^t$. Its coefficients are integral, and $Q_j\mid H_j$ because the unit is nontorsion. For every residue root of order $v$, the corresponding primitive root of unity therefore gives $H_j([a])\equiv0\bmod 2^{j+1}$. Multiplying over all primitive $`v`$th roots shows that the nonzero rational integer $|\mathrm{Res}(\Phi_v,H_j)|$ is divisible by $2^{(j+1)a_v}$. For its archimedean bound write $G_j^{[t]}(z)=G_j^{(t)}(z)/t!$. At each primitive root $z$,
```math
           G_j^{[t]}(z)=\Phi_v'(z)^t H_j(z),\qquad
           |G_j^{[t]}(z)|\le w_j\binom{s_j}{t}.
```
The product of $|\Phi_v'(z)|$ is its absolute discriminant. This gives the sharper assertion with $t$, and the binomial expansion of $(1+1/\delta_v)^{s_j}$ gives (2). The usual cyclotomic discriminant formula gives $\delta_v=v/\prod_{\ell\mid v}\ell^{1/(\ell-1)}$ for primes $\ell$ in the product.

This supplies a test on the submitted words alone. Form the monic gcd $J$ of all $G_i\bmod2$. Every irreducible factor of $Q_0\bmod2$ must occur in $J$. For a factor of $J$ whose roots have odd order $v$, a single level violating (2) with $a_v$ replaced by the degree of this factor eliminates it completely. The integer resultant of the stripped word gives the sharper order budget $a_v\le v_2(|\mathrm{Res}(\Phi_v,H_j)|)/(j+1)$. If every factor is eliminated, the final sumset must cover the prime field under the finite chain hypotheses.

For Lehmer's degree-ten polynomial, reduction modulo two gives two distinct irreducible quintics,
```math
        (T^5+T^3+T^2+T+1)(T^5+T^4+T^3+T^2+1).
```
Neither has a root equal to one, so all ten roots have order $31$, giving $a_{31}=10$. The integer resultants of $\Phi_{31}$ with the listed polynomials of $\tau$ and $\tau^2$ are $1024$ and $1048576$. They can be obtained by taking the determinants of multiplication by $1+T+\cdots+T^{30}$ in the two degree-ten power bases. The bound $10(j+1)$ on the valuation is attained at every subsequent squared power as well. Indeed two is unramified here by squarefreeness, and $z^{2^j}-1$ is a two-adic unit at every conjugate $z$. The valuation of the resultant is the sum of those of $z^{31\cdot2^j}-1$. At $j=1$ each is at least two and their sum is twenty, so they all equal two. Each further squaring then increases each valuation by exactly one. This verifies the precision of the local congruence beyond the two steps covered by the missing-residue example. [The two degree-ten polynomials and the working two-step chain](when-a-short-binary-collision-forces-coverage-at-a-power.md#using-parity-alone-at-consecutive-squarings)

## Squarefree support polynomials at late levels

For every $W$ there is a constant $B(W)$ depending only on $W$ such that any level with $w_j\le W$ and $j+1\ge B(W)$ satisfies
```math
     Q_j(T)\prod_{v:a_v>0}\Phi_v(T)\mid G_j(T)\quad\text{in }\mathbb Z[T].
```
Consequently $s_j\ge d+\sum_{v:a_v>0}\varphi(v)$ and $`\bar Q_0\,\mathrm{rad}(\bar Q_0)\mid\bar G_j`$ in characteristic two. In particular a word whose support polynomial is squarefree modulo two cannot have weight at most $W$ past this absolute level, regardless of its span or the sizes of all other witnesses. Equation (1) bounds the number of low-weight levels anywhere along the chain. The squarefree condition rules out even one such level sufficiently late.

It suffices to separate nonzero signed sums of at most $W$ odd-order roots of unity from zero two-adically. Here is a proof for these unramified roots. For each choice of signs $\epsilon_i$ define integral polynomials $C_b$ recursively by
```math
       \sum_i\epsilon_i X_i^{2^b}
           =\sum_{l=0}^{b}2^l C_l(X)^{2^{b-l}} .
```
These polynomials have integer coefficients. The assertion starts with $C_0=\sum\epsilon_i X_i$. For the next numerator use the preceding identity at $X^2$ and subtract the terms with $l<b$. The congruence $C_l(X^2)\equiv C_l(X)^2\bmod2$ gains a power of two on each further squaring, giving divisibility of each resulting summand by $2^b$.

Given nonzero residues $a_i$ in the algebraic closure of the field of two elements, work in an unramified extension containing all their lifts $[a_i]$. Its Frobenius automorphism takes these lifts to their squares. For $S=\sum_i\epsilon_i[a_i]$ the condition $2^b\mid S$ is equivalent to $C_0(a)=\cdots=C_{b-1}(a)=0$. Indeed, assuming all these earlier residues vanish, in the formula at exponent $2^b$ each $l<b$ contributes a multiple of $2^{l+2^{b-l}}$, hence of $2^{b+1}$. The left side is the $`b`$th Frobenius iterate of $S$ and has the same valuation. Thus lifting divisibility from $2^b$ to $2^{b+1}$ requires exactly $C_b(a)=0$. This proves the equivalence by induction.

The ideals generated by the first $b$ polynomials modulo two stabilize by the Hilbert basis theorem. For some finite $B$, vanishing of the first $B$ therefore implies vanishing of every one, or equivalently $S=0$. Taking the maximum over the finite list of arities and signs gives $B(W)$. Apply this to the signed powers in $G_j([a])$, using the previously proved divisibility by $2^{j+1}$. It follows that every indicated $\Phi_v$ divides $G_j$ over the rationals. The cyclotomic factors are pairwise coprime and distinct from $Q_j$, proving the claim. This argument supplies no numerical general value for $B(W)$.

## A tail of the signed words as an integer quotient

For $0\le j<k$ set $A_j=\mathbb Z[T]/(G_j,\ldots,G_{k-1})$ as an additive group. It is finitely generated because each word is monic after normalization. Reduction modulo $2^{j+1}$ and division by the common monic factor $Q_j$ at that precision give a surjection
```math
                       A_j\longrightarrow
                          (\mathbb Z/2^{j+1}\mathbb Z)^d .             \tag{4}
```
Indeed $G_i$ is divisible by $Q_i\equiv Q_j\bmod2^{j+1}$ at every $i\ge j$. If the rational polynomial gcd of the tail has degree $g<d$, at least $d-g$ torsion invariant factors of $A_j$ must be divisible by $2^{j+1}$. This follows by comparing the dimensions over $\mathbb F_2$ of $2^j A_j/2^{j+1} A_j$ and the corresponding quotient of the target. For a coprime pair $G_j,G_i$ with $i>j$, the pair quotient has order equal to the absolute resultant. Sylvester's determinant bound consequently gives
```math
       (j+1)d\ln2\le \ln|\mathrm{Res}(G_j,G_i)|
                   \le (s_i\ln w_j+s_j\ln w_i)/2.                    \tag{5}
```
The torsion test (4) still applies when the resultant vanishes.

There is also a span bound relative to the native degree, with no restriction on the number of terms. Write $t_i=s_i-d$ and $A_i'=G_i/Q_i$. For every $i>j$,
```math
       2^{j+1}\le \|A_i'\|_1+\|A_j'\|_1
              \le \min(3^{t_i},2^{t_i}\sqrt{w_i})+
                   \min(3^{t_j},2^{t_j}\sqrt{w_j}).                  \tag{6}
```
Indeed $A_i'G_j-A_j'G_i=A_i'A_j'(Q_j-Q_i)$ is nonzero since $M(Q_i)>M(Q_j)$. Its coefficients are divisible by $2^{j+1}$ and bounded by the displayed sum of norms since all signed word coefficients have magnitude at most one. Every complex root of a monic signed word of degree $s$ has modulus strictly below two by comparing the leading power with the sum of all smaller powers. Thus its degree-$`t_i`$ monic cofactor has coefficient sum in absolute value at most $3^{t_i}$. The other estimate is $`\|A_i'\|_1\le2^{t_i}M(A_i')\le2^{t_i}M(G_i)\le2^{t_i}\sqrt{w_i}`$ by Jensen and Parseval. Among levels at least $J$, at most one can have $s_i-d<J\log_3 2$. If every witness through the chain has span at most $d+t$, applying (6) to the last two witnesses gives $k\le2+t\log_2 3$ for $k\ge2$.

A separate bound records repeated roots. Let $m_a$ be the multiplicity of $a$ in $Q_0\bmod2$ and put $U=2^k$. Then
```math
       U\sum_{a:m_a\ge U}(m_a-1)\le d(\log_2 d+2).                  \tag{7}
```
To see this, choose a two-adic root $z$ over $a$. Its local field has ramification index $e\le m_a$, since each embedding of its maximal unramified subfield extends to $e$ embeddings with the same residue. The lift $[a]$ lies in that unramified subfield, so $v_2(z/[a]-1)\ge1/m_a$. Squaring a principal unit at valuation $b$ gives valuation at least $\min(2b,b+1)$. At $m_a\ge U$ this implies $v_2(z^U/[a]^U-1)\ge U/m_a$. The $m_a$ distinct powered roots above the corresponding residue consequently contribute at least $U(m_a-1)$ to the two-adic discriminant valuation of $Q_k$. Its absolute discriminant is at most $d^d M(Q_k)^{2d-2}<d^d 2^{2d}$ by Hadamard in the Vandermonde determinant. Summation proves (7). If $U\ge2(\log_2 d+2)$, each low multiplicity contributes at most $U$ per root, and the high multiplicities after discounting one per root contribute at most $d/2$ by (7). Thus the number of distinct residue roots is at least $d/(2U)$. The radical of $J$ therefore has at least this degree.

The weight bound (1) grows with $W$, and (2) depends on the residual orders and span of the actual words. They leave the unrestricted, uniform bound on chain length unresolved.
