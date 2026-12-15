# Ordinary subset sums at all lifts of one prime multiplier

Let $a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor$, let $x\in\mathbb F_p^\times$ have order at least $\lceil\log_2p\rceil$, and let $t\ge1$. At a lift $z\bmod p^t$ of $x$ read every binary word of width $a$ as $U(z)=\sum_{i<a}u_i z^i\bmod p^t$. Write $Y_{a,t}(z)$ for the number of readings. All the statements about varying $x$ hold at every sufficiently large prime.

**For each fixed depth $t$, the original uniform exponential growth assertion is equivalent to a uniform positive exponent for the largest $Y_{a,t}(z)$ over the lifts of each eligible $x$.** When there is a collision at $x$, every lift except one class modulo $p^2$ attains this maximum at every depth $t\ge2$. Their partitions of the words agree exactly. Allowing the depth to grow changes the answer. The maximum always equals $2^a$ once

~~~math
                          t>\tfrac14\ln a\,(\ln(3a))^3 .
~~~

At reductions of the degree-ten Lehmer polynomial, depth six already gives $2^a$ on all these lifts. The proof excludes a sixfold root of a signed polynomial of *arbitrary degree* in an explicit real interval containing the inverse Salem number.

## Which equalities survive each lift?

If all readings are distinct at $x$, they stay distinct at every lift. Otherwise there is a unique monic irreducible polynomial $P\in\mathbb Z[T]$ appearing as a factor of a nonzero signed return of degree less than $a$ and satisfying $P(x)=0\bmod p$. Its roots are nontorsion units. Its reduction has a simple root at $x$.

Indeed, factor the nonzero differences of binary words over the integers, first removing their powers of $T$. A monic irreducible factor $F$ of any such word has degree below $a$, constant coefficient of absolute value one and $M(F)\le\sqrt a$ by Parseval and Jensen. Thus $`\|F\|_1\le2^a\sqrt a`$. Distinct such factors have nonzero resultant of magnitude at most $(2^a\sqrt a)^{2a}<p$ for large $a$. The nonzero resultant of $F,F'$ is likewise bounded by $(a2^a\sqrt a)^{2a}<p$. These estimates follow from Hadamard on the Sylvester matrix and $p>2^{2^a-1}$. Uniqueness and simplicity follow. A cyclotomic factor of order $r$ has $\varphi(r)<a$, implying $r\le 2a^2$ by $\varphi(r)\ge\sqrt{r/2}$. Its reduced root has order at most $r$, below eligibility. [Related short-width partition lifting](../2026-12-13/full-binary-partition-lifting-at-twice-the-resultant-degree-threshold.md)

Let $\xi\in\mathbb Z_p$ be the simple root of $P$ reducing to $x$, and take any $p$-adic representative of $z$. Put $s=\min(t,v_p(z-\xi))$. If $W=U-V\ne0$, then

~~~math
         W(z)=0\pmod {p^t}\quad\Longleftrightarrow\quad
                              P^{\lceil t/s\rceil}\mid W
                                  \quad\text{in }\mathbb Z[T].          \tag{1}
~~~

In fact the factors of $W$ other than $P$ are units on the whole residue disk. Simplicity gives $v_p(P(z))=v_p(z-\xi)$ by writing $P(z)-P(\xi)$ as $z-\xi$ times a unit. This proves (1) including the distinguished lift itself. For $s<t$ there are $(p-1)p^{t-s-1}$ classes at that distance, and for $s=t$ there is one. The classes with $s=1$ give the finest partition. For any two random words, (1) also computes the collision probability on a uniformly random lift: if $e$ is the multiplicity of $P$ in their nonzero difference, the probability is zero at $e=0$ and $p^{1-\lceil t/e\rceil}$ at $e\ge1$. Identical words agree with probability one.

For $H=\ln M(P)$, a nonzero difference divisible by $P^m$ satisfies $mH\le(\ln a)/2$. Also $H>2/(\ln(3\deg P))^3$ by Voutier. These inequalities prove the stated universal depth cutoff. For a fixed source there is a width-independent bound too. If $b$ conjugates lie strictly inside the unit circle, their negative log radii sum to $H$. For $0<u<H/b$, Jensen on the circle $|T|=e^{-u}$ after removing the initial monomial of $W$ gives

~~~math
             m(H-bu)\le -\tfrac12\ln(1-e^{-2u}).
~~~

Indeed each inside root contributes $\max(0,-\ln|\alpha_i|-u)$ and the signed coefficients have squared radial norm at most $1/(1-e^{-2u})$. Thus for each fixed source every sufficiently deep generic lift distinguishes all words at the original width as the field prime varies. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

## The positive exponent at fixed depth

Projection immediately gives $Y_{a,t}\ge Y_{a,1}$. For the converse suppose the original uniform bound fails. Then fixed nontorsion algebraic units with $H$ arbitrarily small exist by the binary transfer theorem. Fix one such $P$ and the depth $t$. At a positive proportion of field primes $P$ has an eligible root $x$. Each lift $z$ of $x$ makes $P(z)^t=0\bmod p^t$, whether or not there is a signed return at the current width. Hence

~~~math
   Y_{a,t}(z)\le \#\{U\bmod P^t:\ U\text{ binary of width }a\}
                     \le (a+1)^{O_{P,t}(1)}M(P)^{ta}.                 \tag{2}
~~~

To see the last estimate, send the free rank-$`td`$ lattice $\mathbb Z[T]/(P^t)$ to the values of the first $t$ Hasse derivatives at all complex roots of $P$, with conjugate pairs viewed in real coordinates. This is a full lattice under the real interpolation isomorphism. At root $\alpha$ every jet coordinate has modulus at most $C_{P,t}(a+1)^t\max(1,|\alpha|)^a$. Enlarge the coordinate box by a fixed fundamental parallelepiped and divide its volume by the covolume. The product of the exponential terms, counting all $t$ coordinates and both dimensions of a complex place, is $M(P)^{ta}$. For any proposed positive exponent choose $tH$ strictly smaller. Then (2) refutes that exponent simultaneously at every lift over the selected primes. This works even with the prime test restricted to any prescribed density-one set. [Equivalence of the native and prime-field exponents and the eligible splitting primes](the-two-dilate-minimum-and-the-unrestricted-binary-growth-problem.md)

## A sixfold-root exclusion at Lehmer's number

Write $L=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$ and $\lambda>1$ for its Salem root. No nonzero signed polynomial of any degree is divisible by $L^6$. Indeed the reciprocal root $1/\lambda$ lies in the interval $[0.8501371,0.8501372]$. Throughout that interval there is no real root of multiplicity six of any convergent power series with constant coefficient one and subsequent coefficients in $`\{-1,0,1\}`$. For a signed polynomial first remove the initial power and normalize its constant coefficient.

Here is the finite certificate. If $u$ were such a root with digits $w_j$, then $\sum_{j\ge0} w_j u^j f(j-n)=0$ for every polynomial $f$ of degree at most five and every $n$, by taking derivatives. Every candidate prefix of length $n$ must therefore satisfy

~~~math
          \left|\sum_{j\lt n} w_j u^{j-n}f(j-n)\right|
                      \le \sum_{k\ge0}u^k |f(k)|.
~~~

The verifier uses twelve explicit products $f(X)=\prod_{i\in I}(X-i)$ of degree five. For all $u$ in the indicated rational interval it bounds the left side by interval arithmetic. On the right the finite part through $J-1=\max I$ uses absolute values. All terms from $J$ onward are positive and the forward differences at $J$ give the exact rational function $\sum_{l=0}^5(\Delta^l f)(J)u^{J+l}/(1-u)^{l+1}$. Starting from the constant digit one, the verifier tries every possible next digit until one inequality fails. By length 24 every branch has failed. All comparisons use rational arithmetic. [Prefix certificate](verify_sixfold_binary_root_interval.py) · [Classical multiplicity problem for power series with coefficients in a real interval](https://doi.org/10.1112/S0024610798005857)

Consequently a fixed reduction of $L$ at an eligible prime has full support at precision six on every lift outside its distinguished class modulo $p^2$, at the original width. The November 2026 preprint of El Otmani, Idris and Sac-Épée gives the least degrees 34 and 115 of signed multiples of $L^2$ and $L^3$. These give the first colliding widths 35 and 116 in the corresponding generic partitions, once $p$ is sufficiently large for these fixed widths. The measure $M(L)^4<2$ guarantees a signed multiple of $L^4$ by Bombieri and Vaaler, also following by pigeonhole from (2). Thus the highest possible multiplicity at $\lambda$ in a signed polynomial is either four or five. The general fixed-depth uniform exponential bound remains open. [El Otmani, Idris and Sac-Épée](https://arxiv.org/abs/2611.18323) · [Earlier restricted-coefficient multiplicity results](https://doi.org/10.1112/S1461157000000474)
