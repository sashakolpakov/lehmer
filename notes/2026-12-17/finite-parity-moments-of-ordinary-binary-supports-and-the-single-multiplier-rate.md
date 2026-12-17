# Finite parity moments of ordinary binary supports and the single-multiplier rate

For any prime $`p`$ and nonzero multiplier $`x`$ write $`a_m=\ln|\{\sum_{i<m}\epsilon_i x^i:\epsilon_i\in\{0,1\}\}|`$, with $`i`$ starting at zero. For positive integers $`K,N`$ form the following Hermitian matrix from the first $`N`$ ordinary counts. Set $`\theta_m=\log_2m\bmod1`$, use $`e(t)=\exp(2\pi it)`$, and take indices $`0\le j,\ell<K`$:

~~~math
 D_{K,N}(x)_{j\ell}=-2\sum_{m\le N}
       \frac{(-1)^m a_m}{m^2} e(- (j-\ell)\theta_m).
~~~

There are absolute constants $`C,c>0`$ such that whenever $`N\ge CK`$,

~~~math
 c\frac{a_K}{K}\le\lambda_{\min}(D_{K,N}(x))
 \le(\det D_{K,N}(x))^{1/K}\le C\frac{a_K}{K}.                     \tag{1}
~~~

In particular take $`N=n=\lceil\log_2p\rceil`$ and $`K=\lfloor n/C\rfloor`$ at large primes. Both statistics in (1) then measure the original binary rate $`a_n/n`$ up to absolute factors, by monotonicity and subadditivity. The determinant and even a fixed positive proportion of the eigenvalues suffice for a lower test. The matrices use ordinary cardinalities through the natural width. The constants in (1) are independent of the order and of the size of the prime.

There is also an arithmetic lower bound for $`g=a_n/n`$ using the positive Mellin matrix of the **global minimum polynomial scores**, which is independent of $`p,x`$. Denote its least eigenvalue in dimension $`K`$ by $`\Lambda_K`$. At multipliers of order at least $`n`$, along every sequence with $`g\to0`$, put $`v=\ln(1/g)`$. Then

~~~math
  \frac{\Lambda_n}{2\ln2}\le
     g\left(1+\frac1{4v}
                  +O\left(\frac{\ln v}{v^2}\right)\right).              \tag{2}
~~~

More generally $`\Lambda_K/(2\ln2)\le (1+o(1))g`$ whenever $`Kv/n\to\infty`$. Thus a lower estimate for the arithmetic matrix transfers with its leading coefficient even at dimensions $`o(n)`$ in this range. The existing marked-unit estimate and a sharp Dirichlet tail bound enter (2). A positive absolute lower bound for the arithmetic eigenvalues at unbounded size remains open. [Global Mellin matrix](parity-twisted-mellin-values-and-the-small-eigenvalues-of-the-score-series.md)

## Positive measure and the accuracy of the finite sum

The log supports are nondecreasing, are bounded by $`\ln p`$, and satisfy $`a_{u+v}\le a_u+a_v`$ by splitting a word into two blocks. Write $`u_m=2a_m-a_{2m}\ge0`$. The Fourier coefficients of $`\mu=\sum_{m\ge1}u_m m^{-2}\delta_{\theta_m}`$ give the infinite-sum matrix $`D_K`$. Indeed $`\theta_{2m}=\theta_m`$ and the substitution $`m\mapsto2m`$ in the absolutely convergent sums gives the alternating formula with $`N=\infty`$. The finite matrix is positive semidefinite for every $`N`$: it uses the measure consisting of the atoms $`u_m/m^2`$ for $`m\le N`$ together with the atoms $`4a_m/m^2`$ at $`\theta_m`$ for even $`N<m\le2N`$, by the same finite substitution.

For a unit vector test its polynomial $`Q(\theta)=\sum_{\ell<K}v_\ell e(\ell\theta)`$. One has $`\int_0^1 |Q|^2=1`$, $`\|Q\|_\infty^2\le K`$ and $`\int_0^1|(|Q|^2)'|\le4\pi K`$ by Parseval and Cauchy–Schwarz. On every interval $`[L,2L]`$, $`L\ge1`$, the function

~~~math
 t\ \longmapsto\ a_{\lfloor t\rfloor}\,|Q(\log_2t)|^2/t^2
~~~

has supremum plus total variation $`O(K a_{2L}/L^2)`$ for integer $`L`$. Indeed each factor is bounded, the first and last are monotone, and the angular argument runs once around the circle. The same estimate with $`a_{4L}`$ holds on replacing $`a_{\lfloor t\rfloor}`$ by $`a_{\lfloor 2t\rfloor}`$. An alternating sum on each interval is bounded by the supremum plus total variation, by partial summation. Starting at $`N+1`$ and doubling, the resulting bounds sum to $`O(K a_N/N^2)`$ by subadditivity. Uniformity over the test polynomial proves

~~~math
                 \|D_{K,N}-D_K\|_{\rm op}\ll K a_N/N^2 .                \tag{3}
~~~

## A lower bound for every eigenvalue and an upper bound for the determinant

Use the variation estimate also to replace each integer sum by its integral on a dyadic block, with the same error. For any integer $`M\ge1`$, doubling telescopes those integrals since $`|Q(\log_2(2t))|=|Q(\log_2t)|`$. The terminal interval tends to zero by boundedness of $`a_m`$ at the fixed prime. Hence

~~~math
 \sum_{m\ge M}\frac{u_m|Q(\theta_m)|^2}{m^2}
 = 2\int_M^{2M}\frac{a_{\lfloor t\rfloor}|Q(\log_2t)|^2}{t^2}\,dt
   +O(K a_M/M^2).                                                       \tag{4}
~~~

The integral including its factor two is at least $`(\ln2)a_M/M`$, by the substitution $`s=\log_2(t/M)`$ and the unit integral of $`|Q|^2`$. Take $`M`$ the ceiling of a sufficiently large absolute multiple of $`K`$. Positivity of the omitted atoms and (4) give $`\lambda_{\min}(D_K)\gg a_K/K`$.

For the descending eigenvalues of $`D_K`$ one has

~~~math
              \lambda_j^\downarrow(D_K)\ll K a_j/j^2
              \qquad(1\le j\le K).                                     \tag{5}
~~~

Indeed (4) with $`Q=1`$ gives $`T(M)=\sum_{m\ge M}u_m/m^2\ll a_M/M`$. The atoms with $`m<M=\max(1,\lfloor j/2\rfloor)`$ have total rank less than $`j/2`$, and the remaining matrix has trace $`KT(M)`$. The min-max principle and the trace bound on its descending eigenvalues give (5), including $`j=1`$ directly. For $`N\ge CK`$, (3) is $`O((K/N)a_K/K)`$ by subadditivity. Thus the lower bound passes to the finite matrix, as does (5) with $`a_K`$ in place of $`a_j`$ on its right. Multiplication of (5) over $`j`$ and $`K!\ge(K/e)^K`$ give (1). In particular any fixed positive fraction of eigenvalues bounded below by a constant implies a positive ordinary binary support rate through (5).

Each odd $`o\le N`$ has one distinct node. Put $`J_o=\lfloor\log_2(N/o)\rfloor`$ and give it weight

~~~math
 w_o=\frac{2}{o^2}\left(a_o-\sum_{j=1}^{J_o}4^{-j}a_{2^j o}\right)
       \ge \frac{2a_o}{o^2\,2^{J_o}}.
~~~

This follows directly by grouping the alternating terms and using $`a_{2^jo}\le2^ja_o`$. Thus Cauchy–Binet gives a finite positive sum with no spectral quantities inside its summands,

~~~math
 \det D_{K,N}
   =\sum_{\substack{S\subseteq\{o\le N:\,o\ {\rm odd}\}\\ |S|=K}}
     \left(\prod_{o\in S}w_o\right)
     \prod_{\substack{s,t\in S\\s\lt t}}4\sin^2\!\left(\pi\log_2(t/s)\right).
~~~

The last product is the squared Vandermonde determinant at the chosen nodes. At the natural width $`N=n`$ and $`K=\lfloor n/C\rfloor`$ a lower bound $`\gamma^K`$ for any portion of this positive sum gives $`a_n\gg\gamma n`$ by (1), with absolute implied constant.

## The arithmetic matrix at a slow multiplier

Let $`P`$ range over minimal polynomials of nontorsion algebraic units and write $`d_P=\deg P`$, $`H_P=\ln M(P)`$ and $`h=\inf_P H_P`$. The arithmetic scores are $`s_m=\min_P(d_P\ln2+\ln\|P^{[m]}\|_1)`$, with roots raised to power $`m`$ with multiplicity and the coefficient one-norm. The global matrix uses the Fourier samples of the positive measure

~~~math
 2h\ln2\,d\theta+\sum_{m\ge1}\frac{2s_m-s_{2m}}{m^2}\,\delta_{\theta_m}.
~~~

Its entries can be evaluated by the convergent parity-twisted Mellin series of the scores. For every candidate of degree $`d`$ and log measure $`H`$, the total atomic mass at indices $`m\ge M\ge2`$ is at most

~~~math
          2\ln2\,(H-h)+d\ln2/M+
             O\big(M^{-2/5}(\ln(2M))^{4/5}\big).                        \tag{6}
~~~

[Parity-sampled measure](parity-twisted-mellin-values-and-the-small-eigenvalues-of-the-score-series.md#the-atom-sum-and-the-constant-mode) · [Sharp critical tail](a-power-saving-for-the-phase-error-in-the-unrestricted-real-hecke-cusp.md#the-sharp-critical-tail)

Choose a marked unit at the slow prime. For an absolute $`C_0`$ this unit satisfies $`H+d(v-\ln v-C_0)/n\le g+O(g^3)`$. This result holds at every sufficiently large prime and every input of order at least $`n`$ with $`g`$ sufficiently small. It also gives $`d=O(n)`$ and $`H=O(g)`$. Bounded-degree finiteness and the degree-height bound then imply $`g\gg(\ln(2n))^{-3}`$ along the sequence. [Marked unit estimate, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Degree-height bound](https://arxiv.org/abs/1211.3110)

Take $`M=\lceil n/(2(v-\ln v-C_0))\rceil`$. Impose vanishing at all $`\theta_m`$ with $`m<M`$ on the polynomial space of dimension $`K`$. It costs at most $`M/2+1`$ independent linear conditions since each point already occurs at the odd part of its index. The trace of the compression of the remaining positive atomic matrix is at most $`K`$ times (6). Thus when $`K>M/2+1`$,

~~~math
 \frac{\Lambda_K}{2\ln2}
 \le h+\frac{H-h+d/(2M)+O(M^{-2/5}(\ln(2M))^{4/5})}
                 {1-(M/2+1)/K}.
~~~

The degree term now costs at most $`d(v-\ln v-C_0)/n`$. The remainder from (6) is $`o(g/v^2)`$ by the logarithmic lower bound on $`g`$, and $`g^3=o(g/v^2)`$. Dropping the nonpositive contribution of $`h`$ after combining terms leaves $`g(1+o(v^{-2}))/(1-(M/2+1)/K)`$ as an upper bound. At $`K=n`$ one has $`(M/2+1)/K=1/(4v)+O(\ln v/v^2)`$, proving (2). If $`Kv/n\to\infty`$ this denominator tends to one, which proves the shorter-dimension statement.
