# The long multiples of sparse angular frequencies

Let $P$ be the minimal polynomial of a nontorsion algebraic unit of degree $d$, with no quotient of distinct roots a root of unity. Write

~~~math
   H=\ln M(P),\qquad L=\ln(1/H),\qquad
   s_j=\sum_{P(z)=0}\left(\frac{z}{\max(1,|z|)^2}\right)^j,\qquad
   S_I=\sum_{j\in I}|s_j|^2/j,\qquad S(K)=S_{[1,K]} .
~~~

Fix $`0<\epsilon<1/3`$ and $C\ge1$. Take

~~~math
    K=\lceil d H^{1/3-\epsilon}\rceil,\qquad
    T=\lceil d H^{-1+\epsilon/4}\rceil,\qquad
    Q=H^{-\epsilon/8},\qquad J=\ln Q .
~~~

Choose any set of positive integers $I$ satisfying

~~~math
       I\subseteq[dH^C,K],\qquad |I|\le H^{-8/3+2\epsilon} .
~~~

Write $\mathcal M(I)$ for the integers $j\le T$ outside $I$ with $j=km$ for some $k\in I$ and integer $m>\sqrt Q$.

**Theorem.** Uniformly over these choices as $H\to0$,

~~~math
          \boxed{\displaystyle
             S_I\ll_{\epsilon,C} S_{\mathcal M(I)}+o(S(K)).}          \tag{1}
~~~

In particular

~~~math
      S_{([1,K]\setminus I)\,\cup\,\mathcal M(I)}
                 \gg_{\epsilon,C} S(K)\gg_\epsilon dH^{-1/3}L .
~~~

There is no extra restriction on the degree or the prime factors of the selected indices. If any fixed positive fraction of $S(K)$ lies on $I$, a positive fraction must occur on large multiples of those very indices outside $I$, possibly **after** $K$. The proof keeps the factors of each index with primes above $Q$ together when splitting signed measures into positive pieces.

The [earlier estimate for multiples](which-multiples-must-carry-the-angular-energy.md#deletion-at-every-cutoff-down-to-the-first-angular-scale) works through $K$ itself with $`\sum_{k\in I}k\le d^{1-\eta}`$ for fixed $\eta>0$. The [degree bound](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights) gives $H^{-1}\ll(\ln d)^3$, so even one allowed $k$ here exceeds that sum limit eventually. The [large term bound](../2026-12-21/removing-large-terms-from-the-short-angular-sum.md#a-bound-independent-of-the-degree) allows deletion of $`c_\epsilon H^{-4/3}L`$ arbitrary indices through $K$ itself. The larger cardinality here comes with the later cutoff $T$. These comparisons concern the implications of small $H$. The existence of polynomials with $H\to0$ is open.

## A restricted tensor estimate

We use the [one prime estimate (4) and its tensor proof](a-restricted-bound-for-a-smooth-divisor-sum.md#one-prime-coordinate) in the following form. Take $U\ge1$ and any collection of primes with finite exponent ranges. Suppose the local matrices are real symmetric with diagonal one and off-diagonal absolute row sums at most

~~~math
             h_p\ll\min(2,U\ln p/J)/\sqrt p .
~~~

The restriction of their tensor product to any principal submatrix of size at most $Q^B$ has norm

~~~math
                         \ll_B \exp(C_B U^{2/3}).                   \tag{2}
~~~

Indeed the cited proof uses just these row sums and the diagonal. With $\delta=\min(1/2,U^{2/3}/J)$ put $r=2-\delta$, $r'=r/(r-1)$. Each local $r\to r'$ norm is at most $`1+h_p`$, and at most $`\exp(O(h_p^2/(\delta\ln p)))`$ when $`p^{1/8}h_p\le c\delta`$. As in the [sum over primes](a-restricted-bound-for-a-smooth-divisor-sum.md#tensor-product-and-restriction), the product is $\exp(O(U^{2/3}))$. The restriction costs at most $Q^{B(2/r-1)}\le\exp(B U^{2/3})$.

We use (2) with $B=24/\epsilon$, so $`|I|\le Q^B`$. Constants below may depend on $\epsilon,C$.

## A weighted inverse on the small primes

Call a positive integer smooth if all its prime factors are at most $Q$, and rough if all exceed $Q$. Write $k=ab$ with $a$ smooth and $b$ rough. Let $\psi$ be the [smooth cutoff](a-restricted-bound-for-a-smooth-divisor-sum.md#the-positive-matrix-from-fourier-inversion), equal to one on $[0,1/2]$ and zero on $[1,\infty)$. Put $`\psi_Q(r)=\psi(\ln r/J)`$ and $F=\lceil dH^{-4}\rceil$. For any real vector $x$ supported on $I$, of norm at most one, put

~~~math
   u_{q,b}=\sum_{a:\,ab\in I}\frac{x_{ab}}{\sqrt{ab}}
                \sum_{r:\,q\mid ar}\frac{\mu(r)}r\psi_Q(r)
                    \qquad(q\text{ smooth},\ b\text{ rough}),
~~~

where the sum over $a$ uses only smooth $a$, and $\mu$ denotes Möbius. Nonzero terms require $r\le Q$ and $qb\le KQ\le F$. We claim

~~~math
          \sum_{q,b} b\phi(q)(F/(qb))^{1/J}|u_{q,b}|^2
                          \ll 1/J .                               \tag{3}
~~~

Here $\phi$ is Euler's totient. Fix $b$. In the matrix for (3) absorb the bounded multiplier $(F/(ab))^{1/(2J)}$ into each input coordinate. The remaining matrix is

~~~math
        \sqrt{\frac{\phi(q)}a}\left(\frac aq\right)^{1/(2J)}
                   \sum_{r:\,q\mid ar}\frac{\mu(r)}r\psi_Q(r).
~~~

We show its norm is $O(J^{-1/2})$ on the indicated columns. For $f(v)=e^v\psi(v)$ the Fourier transform with kernel $e^{-itv}$ is $`O(\exp(-c|t|^{3/4}))`$. Indeed in the defining convolution each uniform factor of radius $h$ tilted by $e^v$ contributes at most $`e^h\min(1,1/(h|t|))`$ and the radii are proportional to $j^{-4/3}$. Use Fourier inversion to replace $`\psi_Q(r)`$ by $r^{-s}$ inside the integral, where $s=(1-it)/J$. Retain all positive integers $r$ in the absolutely convergent series under this integral.

Put $`U=1+|t|`$. Multiply the resulting matrix by $\zeta(1+s)$. It is a row and column restriction of a tensor product over $p\le Q$, since primes above $Q$ cancel against their zeta factors. With $v=p^{-1/2}$, $w=p^{-1/J}$, $y=p^{-s}$, $`h_0=1`$ and $`h_i=\sqrt{1-v^2}`$ for positive $i$, the factor at row exponent $i$ in $q$ and column exponent $j$ in $a$ is

~~~math
  M_{ij}=
  \begin{cases}
       h_i(v/\sqrt w)^{j-i},&i\le j,
       \\ -h_i v\sqrt w\,y/(1-v^2y),&i=j+1,
       \\ 0,&i>j+1 .
  \end{cases}
~~~

In fact $i=j+1$ forces $p\mid r$ and replaces $1-p^{-1-s}$ by $-p^{-1-s}$. Extend the rows to all exponent choices to bound the norm from above. Write

~~~math
 D_j=\sum_{i\le j}h_i^2(v^2/w)^{j-i}
     =1+(p^{1/J}-1)\frac{1-(p^{1/J}/p)^j}{p-p^{1/J}} .
~~~

For $J\ge4$, $`1\le D_j\le1+O((\ln p)/(Jp))`$ since $p\le Q$. Its product over these primes is bounded by the elementary bound $`\sum_{p\le Q}(\ln p)/p\ll J`$. The diagonal of $`M^*M`$ is at most $`D_j+1/(p-1)`$, so the product of the local diagonal maxima is $O(J)$ by the [elementary prime estimates](a-restricted-bound-for-a-smooth-divisor-sum.md#the-positive-matrix-from-fourier-inversion). For $`j<l`$ the Gram entry equals

~~~math
       (v/\sqrt w)^{l-j}
             \left(D_j-\frac{(1-v^2)w\overline y}{1-v^2\overline y}\right).
~~~

The bracket is $O(\min(2,U\ln p/J))$, by subtracting one in each term and using $`|1-w\overline y|\ll\min(2,U\ln p/J)`$. The geometric ratio $v/\sqrt w$ is at most $p^{-3/8}$ and at most $\sqrt{e/p}$. Hence the absolute Gram entries after division by the local diagonal maxima are dominated by matrices as in (2), taking diagonal one. The column restriction therefore gives a squared norm $`O(J\exp(C_B U^{2/3}))`$ after the zeta multiplication.

Finally $`|1/\zeta(1+s)|\ll U^2/J`$ by the [elementary estimate (3)](removing-frequencies-up-to-the-square-root-of-the-degree.md#smooth-cutoff-and-euler-factors). The Fourier integral converges with the required $O(J^{-1/2})$ norm since $3/4>2/3$. Squaring and summing over $b$ proves (3).

## Keeping the full pullback on the large primes

Let $`C_{q,b}`$ be counting measure on the roots of $`\Phi_q(X^b)`$, with $`\Phi_q`$ the cyclotomic polynomial. Equivalently these are all $`b`$th roots of primitive $`q`$th roots. The mass is $b\phi(q)$. For the coefficients above set

~~~math
  \mathcal C=\sum_{q,b}u_{q,b}C_{q,b},\qquad
  M_0=\sum_{q,b}b\phi(q)|u_{q,b}| .
~~~

By Cauchy–Schwarz, (3) and $`\sum_{q\mid ar}\phi(q)=ar`$,

~~~math
       M_0^2\ll J^{-1}\sum_{ab\in I}\sum_{r\le Q}abr
           \ll J^{-1}Q^2 K |I|\ll d H^{-7/3+3\epsilon/4}/J.           \tag{4}
~~~

In particular $`M_0^2/F=o(1)`$. We claim that for any $V\ge F$,

~~~math
 \sum_{1\le l\le V}\frac{|\widehat{\mathcal C}(l)|^2}{l}
                        \ll 1+\frac{\ln(V/F)}J .                     \tag{5}
~~~

It suffices to prove the estimate with either sign of the coefficients kept separately, replacing them by their absolute values. The left side is at most $e$ times the full sum with weights $e^{-l/V}$. In this full sum the kernel on two unit complex numbers $z,z'$ is $`-\ln|1-e^{-1/V}z\overline{z'}|`$.

Two orders $q\ne q'$ have disjoint supports even for different rough $b,c$, because the smooth part of each root order is exactly $q$ or $q'$. Their cross term is bounded above by $b\phi(q)c\phi(q')/(2V)$ by the nonzero integral resultant of the two monic polynomials and

~~~math
              |1-e^{-\tau}z|^2\ge e^{-\tau}|1-z|^2\quad(|z|\le1).
~~~

For equal $q$ let $g=\gcd(b,c)$ and $`h=\mathop{\mathrm{lcm}}(b,c)`$. The moments of $`C_{q,b}`$ vanish unless $b\mid l$, when they equal $`b c_q(l/b)`$ with $`c_q`$ the Ramanujan sum. Since $h/b,h/c$ are prime to $q$, both $`c_q((h/b)n)`$ and $`c_q((h/c)n)`$ equal $`c_q(n)`$. Thus the cross term is exactly

~~~math
                  g\sum_{n\ge1}e^{-hn/V}\frac{|c_q(n)|^2}{n}.
~~~

The diagonal pairs of equal primitive roots in this last sum give $\phi(q)\ln(1/(1-e^{-h/V}))$. For the other pairs use the same contraction inequality and

~~~math
 \ln|\mathop{\mathrm{disc}}\Phi_q|
       =\phi(q)\left(\ln q-\sum_{p\mid q}\frac{\ln p}{p-1}\right).
~~~

Indeed, differentiating $`\prod_{r\mid q}(X^{q/r}-1)^{\mu(r)}`$ at the primitive roots gives the factor $q$ in absolute value from $r=1$. For $r>1$ the product of $`|1-z^{q/r}|`$ over those roots is $`\Phi_r(1)^{\phi(q)/\phi(r)}`$. Only primes contribute after weighting by $\mu(r)$, since $`\Phi_p(1)=p`$ and $`\Phi_r(1)=1`$ for squarefree composite $r$, by factoring $(X^r-1)/(X-1)$ at one.

As $-\ln(1-e^{-u})\le-\ln u+u/2$ for $u>0$, the cross term is at most

~~~math
      g\phi(q)\left(\ln\frac{V}{qh}
                 +\sum_{p\mid q}\frac{\ln p}{p-1}\right)
                 +\frac{bc\phi(q)^2}{2V}.
~~~

The last errors together with the distinct-order terms cost at most $`M_0^2/(2V)`$. All primes of $q$ are at most $Q$, so the prime sum costs $O(J)$. Since $h\ge\sqrt{bc}$, the bracket is at most

~~~math
           O\left((J+\ln(V/F))
                        (F/(qb))^{1/(2J)}(F/(qc))^{1/(2J)}\right)
~~~

using $qb,qc\le F$ and $\ln x\le J x^{1/J}$ for $x\ge1$. For each $q$ the matrix on the rough indices with entries $g/\sqrt{bc}$ has norm $`O_B(1)`$ by (2). Its local factors are $`p^{-|i-j|/2}`$ for $p>Q$, so $U=1$ suffices and the number of rough indices is at most $`|I|`$. Applying (3) now proves (5).

For a prime $p\le Q$ put $`\mathcal C'_p=\sum_{q,b}u_{pq,b}C_{q,b}`$. Its total absolute mass is at most $`M_0/(p-1)`$. Its weighted sum in (3) is at most $p^{1/J}/(p-1)$ times the original, by $\phi(pq)\ge(p-1)\phi(q)$. Thus (5) holds with an extra factor $1/p$ on the right, up to an absolute constant. All these bounds also hold for each sign separately.

## Using the later cutoff

Put $S=S(K)$. By [the angular lower bound and the translated interval estimate (3)–(4)](which-multiples-must-carry-the-angular-energy.md#partial-sums-and-abel-weights),

~~~math
   S\gg_\epsilon dH^{-1/3}L,\qquad
   S(V)\ll (1+\ln(V/K))S\quad(V\ge K),
~~~

since $d^2/K\ll S$. Define

~~~math
 \lambda=\frac{H^{1-\epsilon/4}L^2}{d},\quad H'=H+d\lambda,\quad
 z_j=e^{-\lambda j}s_j/\sqrt j,\qquad A=\sum_{j\ge1}|z_j|^2 .
~~~

We have $\lambda K=o(1)$ and $\lambda T\ge L^2$. The bound for $S(V)$ through $T$ and in dyadic intervals beyond $T$ gives $A\ll L S$. In view of (4),

~~~math
          L^3 H'M_0=o(\sqrt S),\qquad L^3 dH'=o(S).                  \tag{6}
~~~

Indeed the square of the first term divided by $S$ is $O(H^{\epsilon/4}L^{10}/(JL))$.

Let $\nu$ be the sum of Poisson probabilities at the folded roots contracted by $e^{-\lambda}$, so its moments are $`\sqrt j\,z_j`$. Write $`\nu_p`$ for its pushforward by the $`p`$th power map. For the pairing $\mathcal B$ with kernel $`-\ln|1-z\overline{z'}|`$ the [folded resultant inequalities (7)](which-multiples-must-carry-the-angular-energy.md#testing-a-selected-family-of-cyclotomic-orders) give

~~~math
 \mathcal B(\nu_p,\nu_r)\le\mathbf1_{p=r}A+(p+r)dH',
   \qquad
 \mathcal B(\nu,C_{q,b})\le b\phi(q) H'.
~~~

Here $p,r$ are primes. The second inequality follows since the pullback is a nonnegative sum of cyclotomic measures.

In pairings of $`\nu_p`$ with $\mathcal C$ or $`\mathcal C'_p`$, truncating the Fourier series at $T$ costs $o(\sqrt S)$ uniformly for $p\le4L^3$, including $p=1$ for $\nu$ with $\mathcal C$. Indeed on $`W<l\le 2W`$ with $W=2^iT$, the squared norm of the weighted moments of $`\nu_p`$ is at most

~~~math
      p e^{-2p\lambda W} S(2pW)
                  \ll p e^{-2^{i+1}L^2}(L+i)S .
~~~

The other squared norm is $O(1+i)$ by (5) at $V=\max(F,2W)$. Apply Cauchy–Schwarz and sum in $i$.

Take one nonnegative sign of $\mathcal C$, with the corresponding coefficients for $`\mathcal C'_p`$. For $`p\le4L^3<Q`$ the full pullback of $`\mathcal C+\mathcal C'_p`$ by the $`p`$th power map contains $\mathcal C$. Indeed $p\nmid b$, so the pullback of $`C_{q,b}`$ contains $`C_{pq,b}`$ and also contains $`C_{q,b}`$ when $p\nmid q$. The remaining measure is a nonnegative sum of cyclotomic measures of mass at most $`2pM_0`$. Factoring differences over the $`p`$th roots gives

~~~math
 H'M_0\ \ge\ \mathcal B(\nu,\mathcal C)
   \ \ge\ \mathcal B(\nu_p,\mathcal C)+\mathcal B(\nu_p,\mathcal C'_p)
                       -2pH'M_0 .
~~~

Average over the $m\gg L^3/\ln L$ primes in $[L^3,4L^3]$ by the prime number theorem. The mean of the $`\nu_p`$ has energy at most $A/m+8L^3dH'=o(S)$. Its pairing against $\mathcal C$ is $o(\sqrt S)$ by (5) and the tail bound. Each $`\nu_p`$ has energy $O(LS)$, so the extra $1/p$ in (5) for $`\mathcal C'_p`$ also gives $o(\sqrt S)$ for the second pairing. Using (6) and recombining the signs proves

~~~math
              \left|\sum_{j\le T} z_j
                       \frac{\widehat{\mathcal C}(j)}{\sqrt j}\right|
                              =o(\sqrt S)                           \tag{7}
~~~

uniformly in $x$. All moments here are real by conjugation symmetry.

## Recovering the selected frequencies

For $k=ab$ and $r\le Q$ the sum of $`C_{q,b}`$ over $q\mid ar$ counts all $`kr`$th roots of unity. Hence

~~~math
       \frac{\widehat{\mathcal C}(j)}{\sqrt j}
              =\sum_{\substack{k\in I\\k\mid j}}
                   x_k\frac{\beta_{j/k}}{\sqrt{j/k}},\qquad
       \beta_m=\sum_{r\mid m}\mu(r)\psi_Q(r).
~~~

Call this map from $x$ to the moments through $T$ the matrix $D$. By (5) at $F$ we have $`\|D\|\ll1`$, and by (7) we have $`\|D^{\mathsf T} z_{[1,T]}\|_2=o(\sqrt S)`$. Now $`\beta_1=1`$ and $`\beta_m=0`$ for $`1<m\le\sqrt Q`$. Thus the columns of $D^{\mathsf T}$ outside $I$ vanish except on $\mathcal M(I)$. Its square submatrix on $I$ is the identity plus a bounded matrix $R$ supported on pairs $k,j$ with $j/k>\sqrt Q$. We have $R^n=0$ whenever $Q^{n/2}>K/(dH^C)$, possible with $`n=O_{\epsilon,C}(1)`$. The finite geometric series gives a bounded inverse. It follows that

~~~math
       \|z_I\|_2\ll o(\sqrt S)+\|z_{\mathcal M(I)}\|_2 .
~~~

Since $\lambda K=o(1)$, squaring proves (1).

## Trading the cutoff against the sum of the selected indices

In fact (1) holds with the same $K,Q$, for **any integer $K\le T\le d/H$**, if the cardinality condition is replaced by

~~~math
            \boxed{\displaystyle
           \sum_{k\in I} k\le d H^{-1/3+\epsilon/2}(T/d)^2.}          \tag{8}
~~~

A fixed constant factor on the right is harmless. Two useful choices of $T$ illustrate the range.

* At $T=\lceil dH^{-1+\epsilon/4}\rceil$ the bound is of order $dH^{-7/3+\epsilon}$. It includes the stated cardinality condition since $k\le K$.
* At $T=K$ we may take any $I\subseteq[dH^C,K]$ with $`\sum_{k\in I}k\le dH^{1/3-3\epsilon/2}`$. A fixed proportion of $S(K)$ survives outside $I$ **by $K$ itself**. For example, if $C=3$, one may delete $\lfloor H^{-2}\rfloor$ frequencies selected anywhere in $[dH^3,2dH^3]$, since their sum is at most $2dH$. The degree bound ensures that this interval contains more than the indicated number of integers for small $H$.

To prove (8), now take $\lambda=L^2/T$. We have $`|I|\ll H^{-C-7/3}`$, so enlarge the fixed $B$ in (2) to ensure $`|I|\le Q^B`$. The proof up to (4) is unchanged and gives

~~~math
       M_0^2\ll J^{-1}Q^2\sum_{k\in I} k
              \ll J^{-1}dH^{-1/3+\epsilon/4}(T/d)^2.
~~~

Again $`M_0^2/F=o(1)`$. Here $H'\ll dL^2/T$, so $`L^6 (H'M_0)^2/S\ll H^{\epsilon/4}L^9/J`$, while $L^3dH'/S\ll H^\epsilon L^4$ by $T\ge K$. This proves (6). The tail estimate uses just $\lambda T\ge L^2$ and $\ln(T/K)\ll L$. Thus all steps through the bound on $`\|z_I\|_2`$ hold without requiring $\lambda K=o(1)$.

For $k\le T/L^3$ one has $\lambda k\le1/L$. The remaining indices of $I$ number at most

~~~math
          \frac{L^3}{T}\sum_{k\in I} k
                \ll L^3 H^{-1/3+\epsilon/2}(T/d)
                \le L^3 H^{-4/3+\epsilon/2}.
~~~

The [large term bound (1)](../2026-12-21/removing-large-terms-from-the-short-angular-sum.md#a-bound-independent-of-the-degree) gives total cost $O(S/L)$ for all terms larger than $3dH$. The rest of these remaining indices cost at most $O(dL^3H^{-1/3+\epsilon/2})=o(S)$. Hence $`S_I\le e^{2/L}\|z_I\|_2^2+o(S)`$ as needed.
