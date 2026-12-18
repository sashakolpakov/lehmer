# Joining short windows of ordinary power strides at every prime

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$ and $x$ of order at least $n$ modulo $p$. Let $Y_n(y)$ count distinct sums of subsets of $1,y,\ldots,y^{n-1}$, with labeled positions, and let $A_n(y)$ be the negative log of the largest probability of a single sum under fair independent inclusion. Thus $\ln Y_n(y)\ge A_n(y)$.

## A stronger exponent on a prescribed list

Put
~~~math
       L=\ln\ln n,\quad v=\frac{\ln L}{L},
       \quad s=\left\lfloor\log_2\frac{L}{(\ln L)^2}\right\rfloor,
       \quad R=2^s,\quad k=\left\lfloor\frac{\ln n}{\ln R}\right\rfloor .
~~~
At every sufficiently large prime, uniformly in $x$,
~~~math
   \boxed{\displaystyle
        \max_{0\le j\le k} A_n(x^{R^j})
                     \ge \left(\frac14-o(1)\right)v\ln p .}             \tag{1}
~~~
In particular one of these ordinary multipliers gives at least $p^{(1/4-o(1))v}$ different sums. With $R=2$ and $k=\lfloor\log_2 n\rfloor$ instead, the proof gives $(\ln2/2-o(1))(\ln p)/L$. This improves the exponent from [a single union of overlapping progressions](ordinary-binary-sums-at-overlapping-power-strides.md#a-list-of-dyadic-strides), at the cost of a longer list.

For either list put $m=\lceil4L/\ln R\rceil$ and $y_j=x^{R^j}$. Suppose the maximum on that list is at most $v\ln p$. Then some $m+1$ consecutive entries, starting at an index $i$, have
~~~math
    A_n(y_i)+(1-1/R)\sum_{j=i+1}^{i+m} A_n(y_j)\ge (1-o(1))\ln p .
~~~
Moreover on the set of exponent positions
~~~math
          I_i=\bigcup_{j=i}^{i+m}R^j\{0,\ldots,n-1\}
~~~
the fair binary sum, using each position just once, has largest atom at most $p^{-1+o(1)}$. The location of the window can depend on $x$.

## Uniqueness from a single residue

Let $\beta,\gamma$ be algebraic units whose minimal polynomials both have a root $z$ modulo $p$. Suppose their degrees sum to $D$, and the sum of their log Mahler measures is $H$. If they are not conjugate, the product of the two minimal polynomials is squarefree. Its discriminant is divisible by $p^2$ by the resultant identity for the discriminant of a product. The Vandermonde matrix of the $D$ complex roots has at each root $w$ a row of norm at most $\sqrt D\max(1,|w|)^{D-1}$. Consequently
~~~math
              \ln p\le\tfrac12 D\ln D+(D-1)H.                          \tag{2}
~~~
In particular $D=o(n/\ln n)$ and $H=O(1)$ force conjugacy. We can also use (2) after powering a residue. For $q\ge1$ the minimal polynomial of $\beta$ divides the minimal polynomial of $\beta^q$ evaluated at $T^q$, over $\mathbb Z[T]$.

## Joining the windows

Set $b=v$ and $t=1/\sqrt{\ln(1/b)}$. Assume $A_n(y_j)\le v\ln p\le bn$ for all $j$. For both choices of $R$ we have $R\le4/(b\ln(1/b))$ for large $n$. Every $y_j$ still has order at least $n$, since just before a first drop the [cycle estimate](the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#an-ordinary-prime-field-estimate-with-no-totient-condition) would give $A_n(y_j)/n\gg1/R$ whereas $bR\to0$.

Use the lattice cost
~~~math
            B_t(I)=\min_M \big((|I|-\mathrm{rank}\,M)t+\ln\det M\big),
~~~
where $M$ runs over integer lattices of relations on the $x^i$ for $i\in I$ modulo $p$ and $\det$ is Euclidean covolume. The full kernel gives $B_t(I_i)\le\ln p$. Suppose, seeking a contradiction, that
~~~math
           B_t(I_i)<\ln p\qquad(0\le i\le k-m).                       \tag{3}
~~~
Apply the [common recurrence argument](ordinary-binary-sums-at-overlapping-power-strides.md#how-far-a-power-chain-can-go) separately on every window, starting at $y_i$ and using strides $1,R,\ldots,R^m$. For each $i$ we obtain a nontorsion algebraic unit $\alpha_i$ with
~~~math
 \begin{gathered}
    \deg\alpha_i\le n-1,\qquad
    H(\alpha_i)\ll b,\qquad \beta_i=\alpha_i^{R^m},\qquad
    H(\beta_i)\ll b,
    \\ P_{\beta_i}(y_{i+m})=0\bmod p ,
 \end{gathered}                                                       \tag{4}
~~~
where $P_\gamma$ denotes the minimal polynomial and $H(\gamma)=\ln M(P_\gamma)$. We do not need $P_{\alpha_i}(y_i)=0\bmod p$.

For an algebraic unit $\gamma$,
~~~math
           \frac{H(\gamma^q)}{\deg(\gamma^q)}
                   = q\frac{H(\gamma)}{\deg\gamma}                     \tag{5}
~~~
by counting each embedding of the smaller field with its extension multiplicity. The [degree lower bound](the-first-derivative-to-reach-one-for-an-arbitrary-binary-collision.md#location-of-the-crossing) gives $H(\alpha_i)\gg(L/\ln n)^3$, uniformly including bounded degrees by finiteness. Since $R^m\ge(\ln n)^4$, (4) and (5) give
~~~math
        \deg\beta_i\ll\frac{n b}{(\ln n)L^3}=o(n/\ln n).                \tag{6}
~~~
Compare $\beta_i^R$ and $\beta_{i+1}$. Their minimal polynomials both vanish at $y_{i+m+1}$ modulo $p$. Powering cannot increase the degree and $H(\beta_i^R)\le R H(\beta_i)\ll Rb$. Therefore (2) and (6) give conjugacy. Iterating, $\beta_{k-m}$ is conjugate to $\alpha_0^{R^k}$.

Put $Q=R^k$, let $h$ be the gcd of $Q$ with all the positive exponents occurring in $P_{\alpha_0}$, and put $\gamma=\alpha_0^h$, $d'=\deg\gamma$. The [cyclotomic containment estimate (1)–(2)](the-cyclotomic-field-between-a-unit-and-its-powers.md) for dyadic $Q$ gives
~~~math
     \deg\alpha_0=h d',\qquad H(\gamma)=H(\alpha_0),\qquad
           H(\beta_{k-m})\ge\frac{Q}{2h}H(\gamma).
~~~
There is an absolute lower bound $d'H(\gamma)\gg1$ by the same degree lower bound and bounded-degree finiteness. Hence $Q\ll n b$. This contradicts $Q>n/R$ since $bR\to0$.

## Charging only the new positions

Thus some window has $B_t(I_i)=\ln p$. The [arbitrary-list Fourier bound (4)](sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#a-low-threshold-for-arbitrary-lists) and $t\to0$ give the claimed bound for the largest atom on this window by Fourier inversion. The same bound on $`E_j=R^j\{0,\ldots,n-1\}`$ gives $B_t(E_j)\le(1+o(1))A_n(y_j)$.

The intersection $E_{j-1}\cap E_j$ contains the first $\lceil n/R\rceil$ sites of $E_j$. Its cost is at least $B_t(E_j)/R$ by concavity in consecutive width at $y_j$. Thus [submodularity and concavity](sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md) give
~~~math
        \ln p=B_t(I_i)
            \le B_t(E_i)+(1-1/R)\sum_{j=i+1}^{i+m}B_t(E_j).
~~~
This proves the assertion about the window. Divide by $1+(1-1/R)m$ to obtain the two bounds for the maximum. If the maximum exceeds $v\ln p$, both bounds for the maximum are immediate.

The argument still allows a slow original multiplier. It gives no absolute positive lower bound on $A_n(x)/n$.

## A shorter list using cubes of primes

One can keep the exponent in (1) with **all strides at most $(\ln n)^{7+o(1)}$**. Keep $R,m,L,v$ from that result. Use only the following strides, specified by $n$.
~~~math
  R^j\quad\text{and}\quad \ell^a R^j
     \qquad(0\le j\le m,\quad 1\le a\le3,\quad
                   16\ln n\le\ell\le32\ln n,\quad \ell\ \mathrm{prime}).
~~~
There are $O(\ln n/\ln L)$ strides for the sparse choice of $R$, since $m\sim4L/\ln L$. For $R=2$ there are $O(\ln n)$ strides and we keep the dense bound $(\ln2/2-o(1))(\ln p)/L$.

More precisely, call a block starting at $z$ successful if it satisfies
~~~math
      \max_{0\le j\le m} A_n(z^{R^j})
         \ \ge\ (1-o(1))\frac{\ln p}{1+(1-1/R)m}.                       \tag{7}
~~~
We can take one common error tending to zero, from the arbitrary-list bound above. Either the block at $x$ succeeds or, for at least three quarters of the indicated primes $\ell$, one of the three blocks at $x^{\ell^a}$ succeeds.

Indeed, if the block at $x$ fails, then all its entries are below $v\ln p$ and the block has cost below $\ln p$ by the argument charging new positions. Equations (4)–(6) give a nontorsion unit $\beta$ marked at $x^{R^m}$ with
~~~math
        H(\beta)\ll b,\qquad d=\deg\beta\ll n b/((\ln n)L^3).
~~~
Exclude primes $\ell$ with either of the following properties.

* The order of $x^{\ell^3}$ is below $n$. Such a prime divides $r=\mathrm{ord}_p(x)$, and if any exist then $r<n(32\ln n)^3$. Thus at most $(1+o(1))\ln n/L$ primes are excluded here.
* The field $\mathbb Q(\beta^{\ell^3})$ is smaller than $K=\mathbb Q(\beta)$. At the first of the three powerings that drops degree we have a generator of $K$ losing degree under the $\ell$-th power. The [prime count shared by all generators](prime-strides-with-full-width-binary-growth-at-every-very-slow-prime.md#counting-the-prime-strides-that-preserve-degree) bounds the product of $\ell-1$ over these primes by $d$. Indeed with $w$ the number of roots of unity in $K$, each such $\ell$ divides $w[K:\mathbb Q(\mu_w)]$, independently of the generator used. Hence this also excludes at most $(1+o(1))\ln n/L$ primes.

By the prime number theorem the original interval has $(16+o(1))\ln n/L$ primes. Fix one of the remaining primes. If all three blocks fail, the very same argument supplies units $\beta_a$ marked at $x^{R^m\ell^a}$ with the same bounds on log measure and degree. Set $\beta_0=\beta$.

Now $H(\beta_{a-1}^\ell)\ll b\ln n$. This time $H$ in (2) can grow, but $D\ln D+DH\ll nb(1+b)/L^3=o(n)$. Thus $\beta_a$ is conjugate to $\beta_{a-1}^\ell$ at each step. Degree preservation and (5) give
~~~math
                 b\gg H(\beta_3)=\ell^3 H(\beta)
                              \gg \ell^3 (L/\ln n)^3\gg L^3 .
~~~
This is impossible and proves the claim. Finally $R^m\le R(\ln n)^4$, proving the stride cutoff. The short list still allows failure of the very first block.
