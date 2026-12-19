# Guessing the block readings from their total

Let $z_1,\ldots,z_N$ be arbitrary elements of an abelian group, and partition the sites into blocks $I_1,\ldots,I_k$. Read each block and their total using bits $b_i$,

~~~math
          T=\left(\sum_{i\in I_a} b_i z_i\right)_{a=1}^k,\qquad
                       Y=\sum_i b_i z_i .
~~~

For sites $I$ write $\Lambda_I$ for the integer kernel of the reading there. Use

~~~math
     B_t(I)=\min_{M\subseteq\Lambda_I}
          \big((|I|-\mathop{\mathrm{rank}}M)t+\ln\det M\big).
~~~

Here $M$ ranges over sublattices, $\det$ denotes Euclidean covolume in the span and $\det0=1$. Write $B_t(N)$ for all sites. For $t,\eta>0$ set

~~~math
                L(t,\eta)=\sum_a B_{t+\eta}(I_a)-B_t(N).
~~~

This difference is nonnegative by taking the direct sum of block trials. All constants below are absolute. No saturation assumption is needed.

**Theorem 1.** For independent bits of arbitrary biases let $p(v,y)=\Pr(T=v,Y=y)$. For every sufficiently large $t$ put $\epsilon(t)=C\exp(-c e^{2t})$. Then

~~~math
 \boxed{\displaystyle
   \mathsf H(T\mid Y)\ \le
          \ \ln\sum_y\left(\sum_v\sqrt{p(v,y)}\right)^2
                      \ \le\ L(t,\epsilon(t)).}                        \tag{1}
~~~

In particular the expected number of guesses of $T$ given $Y$ in decreasing conditional probability order is at most $\exp L(t,\epsilon(t))$. There is no error proportional to the word length in (1).

For every real $r\ge1$ and $t\ge C+\tfrac12\ln r$ the number of guesses $G$ satisfies

~~~math
  \boxed{\displaystyle
      (\mathbb E G^r)^{1/r}
          \le \exp L\left(t,C\exp(-ce^{2t}/r)\right).}                 \tag{2}
~~~

**Theorem 2.** Use the full binary support and no probability law. For each possible total $y$, let $N_y$ count the distinct tuples of block readings giving $y$. For $0<\eta\le1$ and all sufficiently large $t$,

~~~math
 \boxed{\displaystyle
        \max_y\ln N_y\le L(t,\eta)
                     + C(1+\ln(1/\eta)) N e^{-2t}.}                    \tag{3}
~~~

Thus this bound applies to the loss in log support on concatenation, including its worst individual overlap.

The proof uses a probability distribution for guesses on the translates of **one** projected lattice. An exact finite index in the number of possible guesses is canceled by the same index in the determinant minimizing problem. Repetition of (1) gives a comparison at the true limiting Shannon rate [below](#the-true-shannon-rate). Estimate (3) gives a direct bound on the [one-multiplier block loss](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#the-finite-experiment). Summability of that normalized loss remains open.

## A Gaussian bound controlled by a single threshold

For a lattice $\Gamma$ in dimension $D$, possibly of smaller rank, put

~~~math
      \Theta_\Gamma(x)=\sum_{v\in\Gamma}e^{-\|v\|^2/(2x^2)},\qquad
      F_t(\Gamma)=\max_{K\subseteq\Gamma}
                      ((\mathop{\mathrm{rank}}K)t-\ln\det K).
~~~

For $x>0$ and $t\ge C+\ln x$,

~~~math
          \ln\Theta_\Gamma(x)
              \le F_t(\Gamma)+CD\exp(-ce^{2t}/x^2).                    \tag{4}
~~~

To see this take $a=t-C_0$ with $C_0$ a large absolute constant and maximize $F_a$ at a primitive $K$ of rank $q$. A maximum exists by discreteness of each exterior power of the lattice. Let $\bar\Gamma$ be the projection off $K$. Every rank-$`j`$ sublattice of $\bar\Gamma$ has determinant at least $e^{aj}$ by lifting it along $K$. Every rank-$`j`$ orthogonal quotient of $K$ has determinant at most $e^{aj}$ by comparison with its kernel. Thus every rank-$`j`$ sublattice of the dual $K^\vee$ in its span has determinant at least $e^{-aj}$ by duality.

A lattice is weakly stable if every sublattice has determinant at least one. By the [stable Gaussian bound (2) and slicing inequality (3)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice),

~~~math
   \Theta_\Gamma(x)\le\Theta_K(x)\Theta_{\bar\Gamma}(x),\qquad
   \ln\Theta_{\bar\Gamma}(x)\le CD\exp(-ce^{2a}/x^2)
                      \qquad(x\le e^a),
~~~

using weak stability of $e^{-a}\bar\Gamma$. By Poisson summation and weak stability of $e^a K^\vee$,

~~~math
     \Theta_K(x)\le\Theta_K(e^a)
          =\frac{(\sqrt{2\pi}e^a)^q}{\det K}
                          \Theta_{K^\vee}(1/(2\pi e^a))
          \le\frac{e^{(a+C_1)q}}{\det K}
~~~

with $C_1$ absolute. Choose $C_0\ge C_1$, then $C\ge C_0$ in the hypothesis and adjust $c$ in the exponential. This proves (4).

## Projecting all blocks at once

Choose any block lattices $M_a\subseteq\Lambda_{I_a}$. Set

~~~math
      M=\bigoplus_a M_a,\qquad
      D=N-\mathop{\mathrm{rank}}M,\qquad
      \Lambda=\Lambda_{[N]} .
~~~

Let $P$ be orthogonal projection off the span of $M$, taking orthonormal coordinates, and put

~~~math
        \Gamma=P\Lambda,\qquad
        M'=\Lambda\cap\mathop{\mathrm{span}}_{\mathbb R}M,\qquad
                              h=[M':M] .
~~~

The projection is a lattice by rationality of the span. In a fixed fiber of $Y$ all projected inputs belong to the same coset of $\Gamma$. For each projected vector in that coset at most $h$ different tuples can occur. Indeed two inputs with the same projection and same total differ by an element of $M'$, and adding an element of $M$ preserves each block value.

For every $K\subseteq\Gamma$ adjoining lifts of a basis to $M'$ gives a sublattice of $\Lambda$ of determinant $(\det M)\det K/h$. This gives the exact index cancellation needed here,

~~~math
                \ln h+F_t(\Gamma)
                        \le Dt+\ln\det M-B_t(N).                      \tag{5}
~~~

In particular if the block lattices minimize at $t+\eta$, then the right side is $L(t,\eta)-D\eta$. The spare $D\eta$ will pay for the last term of (4).

## Guessing probabilities and the entropy estimate

Let $X=P(b-\mathbb E b)$, where $b$ is the vector of bits. At a given total $y$ take all attainable pairs $(v,x)$ consisting of a tuple $v$ and centered projection $x$. Give the pairs probability proportional to $`e^{-\gamma\|x\|^2}`$, and denote the marginal on tuples by $q(v\mid y)$. For the actual random pair, since multiplicities at each projected point are at most $h$,

~~~math
         \frac{1}{q(T\mid Y)}\le
              h\sum_{w\in\Gamma}
                     \exp(-\gamma\|w\|^2-2\gamma\langle X,w\rangle).
                                                                         \tag{6}
~~~

Independence, the unit range of a bit and $`PP^*=I_D`$ give for every real $a$,

~~~math
             \mathbb E e^{a\langle X,w\rangle}
                                   \le e^{a^2\|w\|^2/8}
~~~

by Hoeffding's lemma. Take $\gamma=1/r$ and the $L^r$ norm in (6). By the triangle inequality,

~~~math
                  \|1/q(T\mid Y)\|_r\le h\Theta_\Gamma(\sqrt r).        \tag{7}
~~~

Indeed each exponential has norm at most $`\exp(-\|w\|^2/(2r))`$. Choose the block minimizers at $t+\eta$ for $\eta=C\exp(-ce^{2t}/r)$. By (4)–(5) the log of the right side is at most $L(t,\eta)$.

In decreasing $q$ order the number of guesses at a tuple is at most its reciprocal probability under $q$. Sorting by true conditional probability can only reduce any increasing moment of the number of guesses, by exchanging inverted pairs. This proves (2).

At $r=1$ Cauchy–Schwarz gives

~~~math
        \sum_y\left(\sum_v\sqrt{p(v,y)}\right)^2
                     \le \sum_{y,v:p(v,y)>0}\frac{p(v,y)}{q(v\mid y)}
                     =\mathbb E [1/q(T\mid Y)] .
~~~

For the other inequality of (1), at a given $y$ apply Jensen to the log of the conditional mean of $\Pr(T\mid y)^{-1/2}$ evaluated on $T$, then average over $y$ and use Jensen again. Equivalently the middle quantity in (1) is the conditional Arimoto entropy of order $1/2$.

## The worst possible overlap

For (3) use the projection $P(b-\mathbf1/2)$ at each binary input. Its squared norm is at most $N/4$. All these points at one total are in a translated lattice, so weighting by a Gaussian at scale $x$ and centering its sum by Poisson summation gives

~~~math
                       N_y\le h\,e^{N/(8x^2)}\Theta_\Gamma(x).
~~~

This centering applies also at lower rank by first taking the component in the span, since the orthogonal offset only decreases the mass. Choose

~~~math
                  x^2=\frac{c_0 e^{2t}}{1+\ln(1/\eta)}
~~~

with $c_0$ sufficiently small. Then (4) applies with its last term at most $D\eta$. Take the block minimizers at $t+\eta$ and apply (5). This proves (3).

## The true Shannon rate

Take a nontorsion algebraic unit $\alpha$ with log Mahler measure $H$. For a fixed bit bias, let $h_n$ be the Shannon entropy of the ordinary reading of $n$ independent bits at $\alpha$ and put $h_\infty=\lim h_n/n$, which exists by subadditivity. There is an absolute $T_0$ such that for every $T\ge\max(T_0,1+H)$ and all $n\ge1$,

~~~math
          \boxed{\displaystyle
                  0\le h_n-nh_\infty\le B_T(n)-nH .}                  \tag{8}
~~~

Here $B_T(n)$ refers to the powers $1,\alpha,\ldots,\alpha^{n-1}$. Indeed use $k$ successive blocks of length $n$ with $t=T-1$ and $\epsilon(t)\le1$. The left side in (1) is exactly $kh_n-h_{kn}$ by independence and shift invariance. Every lattice of relations in width $w$ has log determinant at least its rank times $H$. To see this use a triangular integer basis of increasing last nonzero positions. The orthogonal residuals remain real multiples of the minimal polynomial with nonzero integer leading coefficients, so have norms at least $e^H$ by Jensen. Consequently $B_t(w)\ge wH$ when $H\le t$. In this case divide (1) by $k$ and let $k$ tend to infinity.

If $H>T-1$ the same proof gives the right side $B_T(n)-n\min(H,T-1)$.

In particular if $s=S_n/n$ is sufficiently small, where $S_n$ is log support, then for one fixed absolute $T$ we obtain

~~~math
           0\le h_n-nh_\infty
                 \le B_{\ln\sqrt2}(n)-nH+
                              C\,\frac{S_n-nH}{\ln(1/s)}
                 \ll S_n-nH .                                        \tag{9}
~~~

To verify the error here let $F$ be the [full gcd](the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#passing-to-support-for-the-actual-gcd) at threshold $\ln\sqrt2$, with log measure $H_F\ge H$. That result gives $H_F\le s$ and $B_{\ln\sqrt2}(n)-nH_F\ll S_n-nH_F$. Its proof, in particular (8) there and the zero-length support bound, gives codimension $O((S_n-nH_F)/\ln(1/s))$ at threshold $\ln\sqrt2$. Use this minimizing lattice as a trial at $T$.

Estimate (9) bounds the loss per block even after arbitrarily many repetitions using the true limiting rate, with no exponentially small error times $n$. It is an upper bound. It does not prove equality of $h_\infty$ with $H$.

## The worst overlap and one count at zero

There is a sharper way to compare actual support losses with individual overlaps for powers. Let $A=A_n$ be the set of ordinary binary readings at a nontorsion algebraic unit $\alpha$. Put $S_m=\ln|A_m|$ and suppose $s=S_n/n$ is sufficiently small. Take $k$ consecutive blocks of size $n$. Use **independent uniform values in $A$** for the unshifted block readings $V_i$, and write

~~~math
 \begin{aligned}
        Y&=\sum_{i=0}^{k-1}\alpha^{in}V_i,\qquad
        N_y=\#\{v\in A^k:\textstyle\sum_i\alpha^{in}v_i=y\},
        \\ Z_k&=\#\{v\in(A-A)^k:\textstyle\sum_i\alpha^{in}v_i=0\},
        \\ L_k&=kS_n-S_{kn}.
 \end{aligned}
~~~

This law is usually different from the law of independent input bits in (1). The tuple in $Z_k$ consists of differences of readings. Each distinct difference at a block is counted once regardless of its number of representations.

**Theorem 3.** For all sufficiently large $k$ with an absolute threshold,

~~~math
 \boxed{\displaystyle
         L_k \ \le\ \mathsf H((V_i)_i\mid Y)
                   \ \le\ \ln\mathbb E N_Y
                   \ \le\ \ln\max_y N_y
                   \ \le\ \ln Z_k
                   \ \le\ C L_k .}                                     \tag{10}
~~~

Moreover $\Pr(\ln N_Y<L_k-a)\le e^{-a}$ for every $a\ge0$. The conclusion holds also at a reducing prime whenever the partition through width $kn$ agrees with the native one. For this transfer no preservation of signed relations of larger coefficients is necessary.

### Proof

Given $Y=y$, the tuples are uniform on the fiber. Thus the conditional entropy is $\mathbb E\ln N_Y=kS_n-\mathsf H(Y)\ge L_k$. Jensen gives the next inequality. The probability bound follows by counting at most $|A_{kn}| e^{L_k-a}$ tuples in the indicated fibers. Subtract a fixed tuple from all others at any given total to see $N_y\le Z_k$.

For the reverse estimate choose one representative tuple for each total in $A_{kn}$. Add any tuple counted by $Z_k$ to a representative. The resulting vector lies in $(A-A+A)^k$, and determines the original total, hence the representative and then the added tuple. Therefore

~~~math
                      Z_k |A_{kn}|\le |A-A+A|^k .                      \tag{11}
~~~

We bound how much larger than $A$ the triple sum can be. Take $F$ and $H_F$ as in the proof of (9), and put $D=\deg F$ and $X=S_n-nH_F$. The [full gcd comparison](the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#passing-to-support-for-the-actual-gcd) gives $D+E_F(n)\ll X$, where $E_F(j)$ is the log volume of $j$ consecutive coefficient shifts minus $jH_F$. By the [recurrence volume estimate (7)–(9)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space),

~~~math
                    \ln|A-A+A|\le nH_F+C X .                          \tag{12}
~~~

Indeed the values on the left are determined by the remainders modulo $F$ of words with digits in $[-1,2]\cap\mathbb Z$. Adding a disjoint half-open unit cube to every such integer remainder in the power basis gives a subset of the image of $[-1,3]^n$ under the remainder matrix. Relative to $[0,2]^n$ in the cited proof this costs just $D\ln2$ in log volume. This upper bound also holds at the reducing prime since reduction maps the native triple sum onto the corresponding modular triple sum.

The [comparison between widths](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#how-one-multiplier-pays-for-the-preceding-drop) gives

~~~math
       S_{kn}\le knH_F+C X\left(1+\frac{\ln k}{\ln(n/D)}\right).
~~~

This step uses only the recurrence estimate and the logarithmic comparison of shift volumes for the fixed polynomial $F$. No minimality among multipliers is used. We have $D\le n/2$ since $D\ll ns$. Hence $L_k\ge kX/2$ for every sufficiently large $k$, uniformly. From (11)–(12),

~~~math
              \ln Z_k\le L_k+C kX\le C' L_k .
~~~

For a reducing prime, (11) holds directly in the finite field. Its right side has the bound just proved, while $S_n,S_{kn}$ agree by hypothesis. This proves (10) in both settings.

### A positive Fourier sum at one multiplier

At a prime write $x$ for the multiplier and use $\widehat\mu(\xi)=|A|^{-1}\sum_{v\in A} e^{2\pi i \xi v/p}$. Then

~~~math
        \mathbb E N_Y
              =\frac{|A|^k}{p}\sum_{\xi\bmod p}
                  \prod_{i=0}^{k-1}
                         |\widehat\mu(x^{in}\xi)|^2 .                  \tag{13}
~~~

Indeed divide $\sum_y N_y^2$ by $|A|^k$ and use Fourier inversion for the difference of two independent totals. In particular (10) gives an upper bound for (13) by $\exp(C L_k)$, with a matching lower bound $\exp(L_k)$. The zero-frequency term is included.

At the [minimizing pairs and the first power-of-two block test](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#a-block-test-at-the-first-power-of-two) write $n=2^j$ and $k=K_j$. The cited lifting argument gives agreement through $kn$. Whenever $s_j$ is sufficiently small, (10)–(13) apply since $K_j s_j\in[\ln2,2\ln2]$. In particular

~~~math
            b_j\asymp \frac1n\ln Z_{K_j}
                 \asymp \frac1n\ln\left(
                  \frac{|A|^{K_j}}p\sum_{\xi\bmod p}
                  \prod_{i=0}^{K_j-1}|\widehat\mu(x^{in}\xi)|^2
                                             \right).
~~~

Thus even the largest list at one total, or the signed return count at zero, is controlled at the scale of the actual loss. A summable bound for this normalized logarithm is still needed.
