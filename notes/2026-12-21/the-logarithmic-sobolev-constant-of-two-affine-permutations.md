# The logarithmic Sobolev constant of two affine permutations

## Energy and the first reversal failure

On the $p$ residues use the permutations

~~~math
                  U(z)=xz,\qquad V(z)=xz+1 .
~~~

Take $p$ an $n$-bit prime and $x$ of order at least $n$. Write $L=\ln p$. With counting measure define

~~~math
        \mathcal E(f)=\frac14\sum_z
       \big(|f(xz)-f(z)|^2+|f(xz+1)-f(z)|^2\big).
~~~

This is the Dirichlet form of the average of the two permutations and their inverses. For $`\|f\|_2=1`$ let $`S(f)=-\sum_z |f(z)|^2\ln |f(z)|^2`$, with $0\ln0=0$. Define three minima on real unit vectors, using the infimum for the last,

~~~math
 \begin{aligned}
       \lambda &=\min_{\sum f=0}\mathcal E(f),
       \\ \lambda_a&=\min_{|\mathop{\mathrm{supp}} f|\le p^a}\mathcal E(f)
                                                   \qquad(0\lt a<1),
       \\ \rho&=\inf_{S(f)\lt L}\frac{\mathcal E(f)}{L-S(f)} .
 \end{aligned}
~~~

Thus $\lambda$ is the spectral gap, $`\lambda_a`$ the least Dirichlet eigenvalue on sets of the indicated size, and $\rho$ the logarithmic Sobolev constant with precisely the normalization above.

**Pointwise theorem.** Suppose that with $v=\lceil\ln n\rceil$ the first $v$ powers have at most $e^{v/1000}$ distinct binary sums. Use the first length $J$ at which two binary words have equal sums at $x$ but different sums at $x^{-1}$. Then at every such input

~~~math
          \boxed{\displaystyle
            \lambda\sim a^2\lambda_a\sim\frac4{27}L\rho
                            \sim\frac{\pi^2}{2J^2}.}                 \tag{1}
~~~

The asymptotics are uniform for $a$ in any compact subinterval of $(0,1)$. The middle constant comes from the support size $p^{2/3+o(1)}$. We also locate the Fourier mass of functions close to the minimizing ratio.

**Without any prefix condition**, let $h$ be the infimum of positive log Mahler measures of algebraic units. At each bit length take each minimum below over all the allowed $p,x$. For every fixed $`0<a<1`$,

~~~math
 \boxed{\displaystyle
     \lim_n\min_{p,x} L^2\lambda
       =\lim_n\min_{p,x} a^2 L^2\lambda_a
       =\lim_n\min_{p,x}\frac4{27}L^3\rho
       =\frac{\pi^2}2 h^2.}                                         \tag{2}
~~~

Consequently uniform exponential growth of the ordinary subset sums is equivalent to the existence of one absolute $c>0$ such that

~~~math
                  L-S(f)\le c L^3\mathcal E(f)                      \tag{3}
~~~

on every input at arbitrarily large bit lengths. We prove (3) with $c=O((\ln n/\ln\ln n)^6)$. The absolute bound remains open. The equivalence uses the [finite-group growth criterion](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#the-two-finite-experiments).

The main lower estimate relates energy to the entropy of a **single vector**. We use the following choices for $b$.

* Universally, take $`b=h_D`$ with $D=\lceil 10 n/\ln n\rceil$, where $`h_D`$ is the least positive log measure of a nontorsion unit of degree at most $D$.
* Under the prefix hypothesis in (1), also allow $b=H$, the log measure from the [first reversal theorem (10)](the-first-drop-of-binary-rank-in-one-prime-cycle.md#one-pair-of-binary-words-separated-by-reversal). Its polynomial $P$ has degree $d\le v$, and $H\le1/1000$.

These numbers are at most $\ln2$ for large $n$ and satisfy $1/b\ll(\ln n/\ln\ln n)^3$ by the [degree estimate (3)](the-second-term-in-the-fourth-root-bound.md). For some absolute $C$, all large $n$ and **every** unit vector of mean zero we have

~~~math
          \boxed{\displaystyle
          \mathcal E(f)\ge\frac{\pi^2 b^2}
                           {2(S(f)+C n^{3/4})^2}.}                  \tag{4}
~~~

## Counting small frequencies at all lengths

Put $k=\lceil n^{3/4}\rceil$, $M=\lceil n(\ln n)^4\rceil$, $\epsilon=n^{-1/5}$. For $k\le m\le M$ let $`N_m`$ count the **nonzero** frequencies $t$ with

~~~math
                    \sum_{i=0}^{m-1}\|t x^i/p\|_{\mathbb R/\mathbb Z}^2
                                    \le\epsilon^2.
~~~

We claim for both choices above that

~~~math
                            N_m\le p e^{-mb}.                        \tag{5}
~~~

Here we spell out how the [window determinant bound (4a)](../2026-12-09/the-sharp-worst-edge-count-at-the-binary-width.md#counting-those-windows-at-every-prime) applies with just the order bound $n$. Suppose $`N_m>0`$. Write $`N=N_m+1`$ to include zero. Form the integer sequences of centered residues for all these starts. Every window of length $l$ lies on a single line modulo $p$ and has Euclidean norm at most $p\epsilon$. If the windows at length $l$ span $\mathbb Q^l$, then

~~~math
                           N\le p(4\epsilon)^l .                     \tag{6}
~~~

Indeed the index of the lattice of vectors on the modular line is $p^{l-1}$. The successive minima in units of $p\epsilon$ are at most one, and their product is at least $p^{l-1}/(p\epsilon)^l$ by taking a determinant. The lattice point count in this ball is at most the product of four divided by each minimum by the [doubling argument (2)](../../research/lehmer-mahler-measure/counting-nearly-lossless-affine-channels-at-a-fixed-transmission-level.md#bounding-the-count-and-the-measure-by-one-determinant). The initial windows at distinct starts are distinct.

Full rank at $l=\lfloor m/2\rfloor$ therefore implies (5). Otherwise let $\ell+1$ be the first deficient length. There is full rank at one, and $`1\le\ell<m/2`$. By (6), $\ell\le L/\ln(1/(4\epsilon))\le D$ for large $n$. The determinant argument gives a primitive polynomial $Q$ with

~~~math
       \deg Q\le\ell,\qquad Q(x)=0\bmod p,\qquad
       N M(Q)^{m-2\ell+1}\le p(8\epsilon)^\ell .                     \tag{7}
~~~

In (7) $M(Q)$ denotes Mahler measure. The proof of the [window estimate (3)](../../research/lehmer-mahler-measure/counting-nearly-lossless-affine-channels-at-a-fixed-transmission-level.md#bounding-the-count-and-the-measure-by-one-determinant) only requires $m>2\ell$, $`2\epsilon<1`$ and the rank conditions for this step. In particular it uses a common recurrence for the integer sequences on a central interval, and the polynomial of the shift on the space generated by short solutions of that recurrence. The choices of radius and length used to guarantee deficient rank in that reference have been replaced here by (6).

No cyclotomic factor of $Q$ can vanish at $x$. Its order $s$ would be at least $n$, and $\varphi(s)>D$ eventually. For an elementary justification, with $t$ distinct prime factors and $s\to\infty$, one has $s/\varphi(s)\le t+1$ by ordering these primes, and $s\ge(t+1)!$, so $s/\varphi(s)=O(\ln s/\ln\ln s)$. Thus $`\ln M(Q)\ge h_D`$ from a factor vanishing at $x$, since $x\ne0$ and any nonunit irreducible factor with nonzero constant term has measure at least two. As $\ln(1/(8\epsilon))\ge2b$ eventually, (7) proves (5) for $`b=h_D`$.

For the pointwise version, the $2^d$ readings on the first $d$ sites are distinct at $\beta$ and hence at $x$ by transfer on the prefix. Therefore $d\ln2\le v/1000$. We have $`\|P\|_1\le 2^d e^H\ll n^{1/1000}`$. Since $`\epsilon\|P\|_1<1`$, the centered integer sequences satisfy the exact recurrence $P$. Indeed each convolution is a multiple of $p$ of magnitude below $p$. Thus $\ell\le d$. Any one nonzero sequence satisfying this recurrence has its first $d$ consecutive windows of length $d$ independent. Its initial $d$-vector is nonzero and the shift has irreducible characteristic polynomial $P$, so the first $d$ iterates span the state space. Hence $\ell=d$ and the only recurrence of degree at most $d$ on all these sequences is a scalar multiple of $P$. It has nonzero ends. The short solution space used in (7) is now nonzero and shift invariant inside the irreducible solution space of $P$, so $Q=\pm P$. This proves (5) for $b=H$.

## A distribution of interval lengths in Fourier space

Take the unitary Fourier transform on the additive group. The averaging operator $f\mapsto(f\circ U+f\circ V)/2$ maps the character at $\xi$ to the character at $x\xi$ times $(1+e^{2\pi i\xi/p})/2$. For the moduli $`u_\xi=|\widehat f(\xi)|`$ the contribution to $\mathcal E$ on that edge is bounded below by

~~~math
   Q_\xi=\tfrac12(u_\xi^2+u_{x\xi}^2)-w_\xi u_\xi u_{x\xi},
                 \qquad w_\xi=|\cos(\pi\xi/p)|.
~~~

It is at least both $`(u_\xi-u_{x\xi})^2/2`$ and $`(1-w_\xi)(u_\xi^2+u_{x\xi}^2)/2`$. The zero vertex has zero mass because $f$ is centered.

Partition the edges of each nonzero cycle into blocks of length between $k$ and $2k$, possible since every cycle has length at least $n$. Call a block good when the sum of $`1-w_\xi`$ there is below $1/k$. Every interval of $m\le M$ consecutive good edges, including repeated turns of a wholly good cycle, has

~~~math
       \sum_{i\lt m}\|\xi x^i/p\|_{\mathbb R/\mathbb Z}^2
                     \le (m/k+2)/k\le\epsilon^2 ,
~~~

by $`1-|\cos(\pi y)|\ge 2\|y\|_{\mathbb R/\mathbb Z}^2`$. Since $`p e^{-Mb}<1`$ eventually, (5) excludes any run of length $M$ or a wholly good cycle.

Assign to each vertex on a maximal run of $s$ good edges, including its endpoints, the length $\ell(\xi)=s$. The remaining vertices get length zero. These assignments are unambiguous since a separating bad block has length at least $k$. Each positive $s$ occurs on at most $(s+1)p e^{-sb}$ vertices by counting the start of each run in (5). With the probability law $`u_\xi^2`$, entropy of the length is at most $\ln(M+1)$. The conditional entropy given length $s$ is at most $L-sb+\ln(M+1)$, also valid at zero. Hence

~~~math
          S(\widehat f)\le L-b\,\mathbb E\ell+2\ln(M+1).
~~~

The [entropic uncertainty inequality (5)](https://math.nyu.edu/~peskin/entropic_uncertainty_principle.pdf#page=2) gives $S(f)+S(\widehat f)\ge L$. Indeed interpolate the Fourier norms $1\to\infty$ and $2\to2$ to get $`\|\widehat f\|_{q'}\le p^{1/2-1/q}\|f\|_q`$ for $1\le q\le2$ and $1/q+1/q'=1$. Taking logarithms and the left derivative at equality at two yields the inequality. Therefore

~~~math
                     b\,\mathbb E\ell\le S(f)+2\ln(M+1).            \tag{8}
~~~

For the energy, a bad block of total cost $`Q=\sum Q_\xi`$ has smallest vertex modulus at most $\sqrt{kQ}$ by its sum of deficits. By Cauchy–Schwarz its oscillation is at most $2\sqrt{kQ}$. It can thus pay simultaneously $1/(100k)$ times the sum of its squared endpoint moduli and $1/(100k^2)$ times the sum of the squares at all its vertices. Use the endpoint payments to extend each good run linearly down to zero over $100k$ extra edges on each side. For endpoint value $a$ the half squared gradient cost of that extension is $a^2/(200k)$. The first Dirichlet eigenvalue of a path with both endpoints zero and $s+200k$ edges is $1-\cos(\pi/(s+200k))$ for this form, by the sine basis. It is at least $\pi^2/(2(s+201k)^2)$ for large $k$, by Taylor's inequality. For vertices of length zero the unused vertex payments suffice for the same bound. Summing and using convexity,

~~~math
              \mathcal E(f)\ge\frac{\pi^2}{2}\mathbb E
                         \frac1{(\ell+201k)^2}
                   \ge\frac{\pi^2}{2(\mathbb E\ell+201k)^2}.         \tag{9}
~~~

Together (8) and (9) prove (4).

## From one vector to all three minima

The gap bound follows directly from (4) since $S(f)\le L$. For the constrained support minimum, center a unit vector supported on at most $p^a$ sites. Its constant projection has squared norm at most $p^{a-1}$. After centering and normalizing, the mass outside its former support is $O(p^{a-1})$, so the entropy is at most $aL+\ln2+O(p^{a-1}L)$ by splitting inside and outside. The energy has increased by a factor of at most $1/(1-p^{a-1})$.

For the logarithmic Sobolev constant, if $g$ denotes the centered and normalized vector and $\sigma^2$ the squared norm after centering, then

~~~math
           L-S(f)\le\sigma^2(L-S(g)+4),\qquad
           \mathcal E(f)=\sigma^2\mathcal E(g).                      \tag{10}
~~~

Here is a direct proof of the entropy estimate, allowing a harmless extra constant compared with [Rothaus' lemma](https://perso.math.univ-toulouse.fr/cattiaux/files/2013/11/CGregress-25-01-21.pdf#page=11). On the uniform probability space of vertices write $`\sqrt p\,f=\sigma(c+Z)`$ where $`Z=\sqrt p\,g`$ has mean zero and variance one. For the real function

~~~math
          B(y)=y^2\ln(y^2/(1+c^2))
~~~

we have $B(c)\le0$ and $B''(c+tZ)\le6+2\ln(1+Z^2)$ for $0\le t\le1$ by Cauchy–Schwarz. The logarithmic singularity is integrable in Taylor's formula along a nonconstant segment. Averaging gives

~~~math
        \mathbb E B(c+Z)\le 3+\mathbb E Z^2\ln(1+Z^2)
                   \le 4+\mathbb E Z^2\ln Z^2.
~~~

Multiplication by $\sigma^2$ proves (10) because $\sigma^2(1+c^2)=1$.

Combining (4) and (10), the ratio defining $\rho$ is bounded below by

~~~math
            \frac{\pi^2 b^2}{2(S(g)+C n^{3/4})^2(L-S(g)+4)} .
~~~

The maximum of $y^2(B-y)$ on $[0,B]$ is $4B^3/27$, attained only at $2B/3$. Taking $B=L+4+C n^{3/4}$ gives the three uniform estimates

~~~math
       L^2\lambda,\quad a^2 L^2\lambda_a,\quad \frac4{27} L^3\rho
                            \ \ge\ (1-o(1))\frac{\pi^2 b^2}{2}.       \tag{11}
~~~

This proves the stated unconditional version of (3) by the degree bound.

## A sine trial function from ordinary binary sums

Suppose $x$ is the reduction of a nontorsion unit with $d\le\lceil\ln n\rceil$ and $`0<H<\ln2`$. For any fixed $`0<a\le 1`$ set

~~~math
           m=\left\lfloor\frac{aL-\sqrt L}{H}\right\rfloor,\qquad
           q=n^5,\qquad c_j=\sqrt{\frac2{m+1}}\sin\frac{\pi j}{m+1}
                        \quad(0\le j\le m+1).
~~~

Thus $`m\asymp_a L/H`$ and $m\ll n(\ln n)^3$. Let $\nu$ be the law of

~~~math
           \sum_{j=1}^m B_j x^{-j}
~~~

for independent uniform digits in $`\{0,\ldots,q-1\}`$. Denote its image under multiplication by $x^i$ by $`\nu_i`$. Use the real unit vector

~~~math
                      f(z)=\left(\sum_{i=1}^m c_i^2\nu_i(z)\right)^{1/2}.
~~~

The support of $\nu$ is a sum of $q-1$ copies of a dilate of the ordinary binary set. The [unit cells and volume estimate (3)–(4)](recovering-the-degree-by-rounding-a-single-doubling-ratio.md#counting-the-lattice-points-with-a-relative-error) show

~~~math
          \ln|\mathop{\mathrm{supp}} f|\le \ln m+mH+O(d\ln n)
                                  \le aL-\tfrac12\sqrt L .           \tag{12}
~~~

We used a native upper bound, since reduction can only decrease the size.

For probabilities $\mu,\mu'$ their affinity $`\sum_z\sqrt{\mu(z)\mu'(z)}`$ is at least one minus their total variation distance. For $1\le j\le m$, translation by one changes $`\nu_j`$ by at most $1/q$ in total variation by changing just the digit $`B_j`$. Under $U$ the component $`\nu_{j-1}`$ goes to $`\nu_j`$, and under $V$ to its translate by one. Matching the components of the shifted mixture with those of the original by Cauchy–Schwarz at each vertex gives, for either permutation $W$,

~~~math
           \langle f,f\circ W\rangle
            \ge (1-1/q)\sum_{j=1}^m c_{j-1}c_j
            =(1-1/q)\cos(\pi/(m+1)).
~~~

No separation of the supports is needed. Consequently

~~~math
             \mathcal E(f)\le (1+o(1))\frac{\pi^2 H^2}{2 a^2 L^2}.   \tag{13}
~~~

All these estimates are uniform for $a$ bounded away from zero. For $\lambda$ use $a=1$ and center the vector, losing a relative $o(1)$ by (12). For $`\lambda_a`$ simply retain (13). For $\rho$ take $a=2/3$, using $L-S(f)\ge L/3$.

Under the prefix hypothesis the pointwise form of (11) applies, while $JH=L+O((\ln n)^2)$ by the first reversal theorem. This proves (1). For (2) use the universal (11) and $`h_D\to h`$. For the other direction fix any nontorsion unit with $`0<H<\ln2`$. The [prime ideal argument](linear-binary-averages-at-a-degree-record.md#determinants-and-reductions-at-this-width) gives a reduction of order greater than $p^{1/3}$ at some prime of every sufficiently large bit length. Apply (13) and then let $H$ decrease to the infimum. This proves (2).

## Where near equality occurs

On inputs in (1) let a real unit vector $f$ give a ratio $(1+o(1))\rho$ and let $g$ be its centered normalization. Uniqueness of the maximum used for (11) forces

~~~math
                     S(g)=(2/3+o(1))L .
~~~

The inequalities (8)–(10) must then be sharp to leading order. In particular with the law $`|\widehat g(\xi)|^2`$,

~~~math
                S(\widehat g)=(1/3+o(1))L,\qquad
                \frac{\ell(\xi)}{J}\longrightarrow\frac23
                         \quad\text{in mean square}.                \tag{14}
~~~

Indeed $H\mathbb E\ell=(2/3+o(1))L$ by (8) and (9), and the entropy assertion follows from the two entropy inequalities used in (8). Each run satisfies $sH\le L$ by (5). Thus $X=H(\ell+201k)/L$ lies in $(0,2]$ eventually, and equality to leading order in (9) implies $\mathbb E X^{-2}-(\mathbb E X)^{-2}=o(1)$. The second derivative of $x^{-2}$ is bounded below by a positive constant on this interval. Hence $`\mathop{\mathrm{Var}}(X)=o(1)`$, which proves (14) since $JH/L\to1$.

The same localization holds on any sequence approaching the universal lower bound (11) for $\rho$, with $H$ replaced by $b$ and $J$ by $L/b$. In particular the lower bound locates a specific family of Fourier intervals relevant to (3). Proving (3) with an absolute constant would require a positive bound beyond the degree-dependent estimate here.
