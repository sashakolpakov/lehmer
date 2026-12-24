# A lower bound from two independent subsets in one block

Let $I$ be a uniform sample of $b$ out of $n$ sites carrying elements of an abelian group. Write $L(I)$ for the fewest deletions making the subset sums on the remaining sites distinct. We give a finite lower bound using the entropy of one uniform subset of prescribed size. The bound also works on irregular sets of sites. We then evaluate the cost at the [sample size in (14)–(15)](a-growing-exponent-for-signed-returns-at-every-prime.md#a-power-of-the-original-multiplier) using a lift to an algebraic order.

## Two subsets and one sample

Fix a block $J$ of $m$ sites, an integer $1\le t\le m/2$, and write $Y$ for the sum of a uniform $t$-subset of $J$. Put $C=\binom mt$ and let $M$ be any upper bound on the natural entropy of $Y$. One may use its collision entropy $`-\ln\sum_y\Pr(Y=y)^2`$ instead. Write

~~~math
 P_{n,b}(m,h)=\Pr(|I\cap J|\ge h)
   =\binom nb^{-1}\sum_{j\ge h}\binom mj\binom{n-m}{b-j}.
~~~

Use any finite family of blocks with nonnegative weights $`w_J`$ satisfying $`\sum_{J\ni i}w_J\le1`$ at each site. The parameters $m,t,C,M$ may vary with the block. Then

~~~math
 \boxed{\displaystyle
   \mathbb E L(I)\ \ge\ \sum_J w_J P_{n,b}(m,2t)
                  \left(e^{-M}-C^{-1}\right)_+.}                    \tag{1}
~~~

Indeed take two independent uniform $t$-subsets $A,B$ of $J$. The probability of equal sums is at least $e^{-M}$, by Jensen for ordinary entropy. The probability of $A=B$ is $1/C$. Conditional on its size, $A\cup B$ is uniform in $J$, **before** testing whether the sums agree. Its size is at most $2t$. Thus a uniform subset of $J$ of any size at least $2t$ can be coupled to contain this union, by adding uniformly chosen sites. If the sums agree and $A\ne B$, at least one deletion is necessary in the block. Now condition on the size of $I\cap J$. Any deletion set making $I$ dissociated must meet every block where such a deletion is necessary. The weight condition proves (1).

For two independent draws from any common law $\nu$ on the $t$-subsets, use the entropy of the sum under that law. Replace the positive part in (1) by

~~~math
        \frac{(e^{-M}-\sum_A\nu(A)^2)_+}{(C\max_A\nu(A))^2}.         \tag{2}
~~~

This follows by comparison of the pair probabilities with the uniform pair law. In particular, for a uniform subfamily of density $\eta$ the replacement is $`\eta^2(e^{-M}-1/(\eta C))_+`$. No uniformity of the union under the biased law is needed.

For $4t\le b\le n/4$ and $m\le n/2$ put $a=mb/n$. We will use

~~~math
             P_{n,b}(m,2t)\ge
                       e^{-4a}\left(\frac{a}{4t}\right)^{2t}.         \tag{3}
~~~

Take exactly $2t$ successes. Any specified $2t$ sites are present with probability at least $(b/(2n))^{2t}$. Conditional on inclusion, the other $m-2t$ sites are absent with probability at least $(1-2b/n)^{m-2t}\ge e^{-4a}$. Use $\binom m{2t}\ge(m/(2t))^{2t}$.

## An entropy bound in the lifted order

Let $\alpha$ be an algebraic integer of degree $f$, with $H=\ln M(\alpha)$ its log Mahler measure and $D$ the absolute discriminant of $\mathbb Z[\alpha]$. Write

~~~math
         G=\tfrac12\ln(f^f/D)+(f-1)H,\qquad
         \vartheta(u)=\sum_{k\in\mathbb Z} e^{-u k^2}.
~~~

For $m\ge f$ and $1\le t\le m/2$, take the sites to be the first $m$ powers of $\alpha$. Any image under an additive homomorphism is also allowed. For every $u>0$ an upper bound for the entropy in (1) is

~~~math
       \boxed{\displaystyle
         M=G+(m-f)H+ut+f\ln\vartheta(u).}                           \tag{4}
~~~

In particular $G\ge0$, and one can use $G+(m-f)H+t(2+\ln(2+f/t))$ by taking $u=\ln(2+f/t)$ and summing a geometric series. The estimate keeps a small error even when $t/f$ tends to zero.

To prove (4), embed the order by all embeddings $\sigma$ and multiply coordinate $\sigma$ by

~~~math
             f^{-1/2}\max(1,|\sigma\alpha|)^{-(m-1)}.
~~~

Use the Euclidean norm with both members of a complex pair, on the real subspace of conjugate-symmetric vectors. The columns $`v_i`$ for $0\le i\lt m$ have norm at most one. The first $f$ form a lattice basis of real volume $e^{-G-(m-f)H}$ by the Vandermonde determinant. Indeed the complex Gram matrix of these columns has real entries and is also their real Gram matrix. The volume at $m=f$ gives $G\ge0$.

Apply Gram–Schmidt to this basis in its given order. The successive lengths $`\ell_i`$ lie in $(0,1]$. The orthonormal coordinates of the embedded sum, exposed in reverse order, are conditionally supported on translates of $`\ell_i\mathbb Z`$. This follows by back substitution on the integer coefficients in the power basis. Subtracting the unconditional mean preserves the translate property. For any translate with step $0\lt\ell\le1$, Poisson summation of the Gaussian gives

~~~math
   \ell\sum_{j\in\mathbb Z} e^{-u(c+j\ell)^2}
       \le \sqrt{\pi/u}\sum_{j\in\mathbb Z}
                 e^{-\pi^2 j^2/(u\ell^2)}
       \le\vartheta(u).
~~~

Comparison with the normalized Gaussian weights on the translate bounds the conditional entropy by $u$ times the conditional second moment plus $`\ln\vartheta(u)-\ln\ell_i`$. The sum of the mean second moments is the total variance of the embedded sum. With $`\bar v=m^{-1}\sum_i v_i`$ this is

~~~math
      \frac{t(m-t)}{m(m-1)}\sum_{i=0}^{m-1}\|v_i-\bar v\|^2\le t .
~~~

Apply the entropy chain rule and $`-\sum_i\ln\ell_i=G+(m-f)H`$. Passing to the image can only decrease entropy. This proves (4).

## The sample below the dissociated rank

Suppose the $n$ sites are the powers of $x$ modulo a prime, starting with one, and $x$ is an image of a nontorsion unit $\alpha$ as above under a ring homomorphism. Write $d$ for the largest dissociated size, $\delta=d/n$, and take

~~~math
         R=\ln(1/\delta),\qquad T=\sqrt R\ln R,\qquad
         b=\lfloor d e^{-T}\rfloor .
~~~

Let $\delta\to0$. Assume $H\le\delta(1+R)$ and define

~~~math
     U=\max(G,f\delta e^T),\qquad X=\ln^+(f/U),\qquad V=R-X\ge T.
~~~

If $U=o(bV)$ then

~~~math
    \boxed{\displaystyle
        \ln\frac{b}{\mathbb E L(I)}
          \ \le\ G+\frac{X+2T+O(\ln R)}{V-5\ln R}\,U.}              \tag{5}
~~~

For example, if $G\ge f\exp(-o(T))$, the right side is at most $G(1+(2+o(1))T/R)$. At the opposite extreme $G\le f\delta e^T$ the cost is $O(f\delta e^T R/T)$.

Indeed $f\delta\gg1$ by the [elementary degree bound (5)](one-base-digit-common-to-all-short-relations.md#frobenius-descent-and-the-sizes-of-the-powers), since $\ln(2f)\le108 f\delta(1+R)$ first implies $\ln f\ge R-O(\ln R)$. In particular $U\gg e^T$ and $b\to\infty$. Choose

~~~math
      m=\left\lceil\frac{U}{\delta R^2}\right\rceil,
               \qquad t=\left\lceil\frac{U}{V-5\ln R}\right\rceil .
~~~

Then $m\ge f$, $m=o(n)$, $t=o(b)$, and $U/R\le t\le2U/T$. Thus $\ln(m/t)\ge R-2\ln R$ for large $R$. Apply (4) on each of $\lfloor n/m\rfloor$ disjoint consecutive blocks. Multiplication by the initial power of $x$ on the block preserves all the relevant equalities. We have $mH=O(U/R)$ and $f/t\le R e^X$. Consequently

~~~math
     M\le G+t(X+\ln R+O(1)),\qquad
     \ln\binom mt-M\ge t(V-3\ln R-O(1))-U\ge\ln 2 .
~~~

Here $a=mb/n\sim U e^{-T}/R^2$, so $a=o(t)$ and $\ln(4t/a)\le T+O(\ln R)$. Equations (1) and (3) yield

~~~math
  \ln\frac b{\mathbb E L(I)}
      \le M+2t\ln(4t/a)+4a+\ln(4a).
~~~

Use $\ln(4a)\le4a$ and substitute $t$. The rounding error is absorbed in (5) because $U\gg e^T$.

## Minimizing inputs and their powers

Under failure of uniform exponential growth, (5) applies on the [retained dyadic bands of (3)](one-multiplier-set-for-all-the-binary-splits-at-a-minimum.md#the-sizes-in-the-tower-of-fields), both at every minimizing input and at its large-girth power from the [digit construction (2)–(3)](one-base-digit-common-to-all-short-relations.md#at-the-same-prime-and-the-same-length). In detail let $s$ be the minimum log count per site and $`f_0,H_0`$ the original lift data. Then $s\to0$,

~~~math
              H_0\le s,\qquad
              f_0\ln(4n)\ll n s^{13/12}/\ln(1/s).
~~~

For the power take a prime $q$ between $s^{-1/2}$ and $2s^{-1/2}$, and use the exponent $`qM_0`$ prescribed by the digit construction. The powered unit has degree at most $`f_0`$ and log measure at most $`qH_0`$, since the step $`M_0`$ preserves log measure. Its image has order at least $n$. For either input the log count per site $s'$ is between $s$ and $3\sqrt s$. Also binary equality through width $n$ lifts, since the absolute norm of a nonzero discrepancy is at most $`n^{f_0}\exp(2n\sqrt s)`$, less than the prime. The [algebraic support bound (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) therefore gives $H\le s'$ by divisibility of the recurrence by the minimal polynomial.

With the rank parameters recalculated at each input, $\delta\ln2\le s'\le\delta(1+R)$ by the [binary Sauer bound](../2026-12-13/how-many-dissociated-subsets-a-passing-weighted-mask-contains.md#counting-one-binary-representative-per-sum). Hence $R=O(\ln(1/s))$, $b\ge n s^{1+o(1)}$, and $`U\ll f_0\ln(4n)=o(b)`$. This proves applicability to both lists. The discriminant and degree in (5) belong to the actual lift used on each list. The estimate retains these costs, so it does not give the $O(R)$ log cost required for the uniform lower bound in (15).
