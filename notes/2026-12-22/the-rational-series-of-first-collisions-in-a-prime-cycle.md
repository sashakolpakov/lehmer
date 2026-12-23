# The rational series of first collisions in a prime cycle

We compute the entire distribution of the time of the first binary collision over all generators, up to a cutoff of order $q/\ln q$ at prime period $q$. The coefficients are eventually periodic on this range with a period independent of $q$. This gives an exact Abel limit and a counting estimate with bounded error.

## The fixed source and the finite counts

Take a nontorsion reciprocal unit $\alpha$ of degree $2d$ whose positive $H=\ln M(\alpha)$ is minimal through degree $2d$, taking the least degree in case of ties. We use the [fixed cyclic quotient](../../research/lehmer-mahler-measure/one-modular-trace-captures-the-reflected-coloring-rate.md) with $Q$ the minimal polynomial of $\alpha+\alpha^{-1}$ and $`\Psi_q`$ that of $2\cos(2\pi/q)$. At each sufficiently large prime $q$ choose $y$ maximizing

~~~math
           b=\gcd(Q(y),\Psi_q(y)),\qquad 2\ln b=qH+o_\alpha(q).
~~~

In $\mathbb Z/b$ take $`C_0=2`$, $`C_1=y`$, $`C_{j+1}=yC_j-C_{j-1}`$. For each nonzero $a\bmod q$ up to sign let $`J_q(a)`$ be the least $t\ge1$ at which two different binary words give the same sum of $`C_{ai}`$ over selected positions $1\le i\le t$. This is finite by the pigeonhole principle.

For each positive integer $r$ define $`\ell_r`$ to be the least degree of a nonzero polynomial with coefficients in $`\{-1,0,1\}`$ vanishing at $\alpha^r$. Use infinity if there is none. Only finitely many are finite. Indeed if $U$ is the log of the largest conjugate modulus of $\alpha$, then $rU\ge\ln2$ precludes such a relation by domination of the leading term at that conjugate. Denote the set of finite indices by $\mathcal R$.

**Theorem.** There is a power series $`F_\alpha(z)`$ with nonnegative integer coefficients, rational with at most simple poles at roots of unity and no other poles, such that

~~~math
       \sum_{a\in(\mathbb Z/q)^\times/\{\pm1\}} z^{J_q(a)}\equiv F_\alpha(z)
             \pmod{z^{M+1}},\qquad M=\lfloor c_\alpha q/\ln q\rfloor, \tag{1}
~~~

for some fixed $`c_\alpha>0`$. The sum here and below uses sign pairs of nonzero residues modulo $q$. With $\varphi$ denoting Euler's totient, put

~~~math
                  A_\alpha=2\sum_{r\in\mathcal R}
                                      \frac{\varphi(r)}{r\ell_r}.
~~~

For $1\le t\le M$ and real $`0<z<1`$ we have

~~~math
 \boxed{\begin{aligned}
       \#\{a:J_q(a)\le t\}&=A_\alpha t+O_\alpha(1),
       \\ (1-z)\sum_a z^{J_q(a)}
              &=A_\alpha+O_\alpha(1-z+(1+q(1-z))z^M).
 \end{aligned}}                                                      \tag{2}
~~~

In particular $z=e^{-1/\ln q}$ recovers $`A_\alpha`$ to $`O_\alpha(1/\ln q)`$. The assertion is pointwise in the source. The series here records first collisions. Its rationality leaves open the analytic behavior of series counting all distinct words across growing degrees. It gives no uniform cutoff on the possible degrees and does not decide whether a missing ternary relation ever occurs.

## Transferring a single collision without a support hypothesis

Set $K=\lfloor H q/(32d\ln q)\rfloor$. Among $0,a,\ldots,Ka$ modulo $q$ two points have circular gap at most $q/(K+1)$. After a sign choice and cancellation,

~~~math
                   a=r/k\bmod q,\quad (r,k)=1,\quad
                   k\le K,\quad 1\le r\le q/(K+1).
~~~

Choose $\beta^k=\alpha^r$. By the [degree argument and the reduction map](the-exceptional-traces-in-one-cyclic-quotient.md#transfer-for-every-bounded-numerator), $\beta$ has degree $2dk$, minimal polynomial $`P_{\alpha^r}(T^k)`$ and log measure $rH$. The map from $\mathbb Z[\beta]$ carrying $\beta$ to $Z^a$ in the free quadratic algebra $Z^2-yZ+1=0$ over $\mathbb Z/b$ is onto. These algebraic facts hold for all reduced fractions with $k$ invertible modulo $q$.

A collision through $t$ gives a nonzero Laurent polynomial

~~~math
                  L(T)=\sum_{i=1}^t c_i(T^i+T^{-i}),\qquad
                                      c_i\in\{-1,0,1\}
~~~

with $L(Z^a)=0$. If $L(\beta)\ne0$, the absolute norm of $\beta^t L(\beta)$ is at least the index $b^2$ of the kernel. Its log is at most

~~~math
         2dk\ln(2t)+2trH
              \le qH/8+64c_\alpha d q < 2\ln b
~~~

for $t\le M$, on taking $`c_\alpha`$ sufficiently small. This proves transfer.

Split the signed exponents in $L$ into residue classes modulo $k$. The powers $\beta^j$ for $`0\le j<k`$ are independent over $\mathbb Q(\alpha)$. Thus each nonempty class gives a ternary relation at $\alpha^r$ of degree at most $2t/k$, after shifting. In particular $r\in\mathcal R$ and $`k\ell_r\le 2t`$.

Conversely every native collision at a reduced fraction gives a finite collision by reduction. All fractions with $r\in\mathcal R$ and $`k\ell_r\le 2M`$ are distinct modulo $q$ up to sign, since their two cross products sum to $`O_\alpha(M)<q`$. Thus there is a bijection of the collision events through $M$ with the corresponding native events, preserving the first time.

## The parity of the first time

Write $j(r,k)$ for the first native trace collision time at $\beta$ for $r\in\mathcal R$ and $(k,r)=1$. This time is always finite. From a shortest ordinary relation $P(\alpha^r)=0$ of degree $`\ell_r`$ take $T P(T^k)$ and add its reflection under $T\mapsto T^{-1}$. Both summands vanish at $\beta$ because $\alpha^{-r}$ is a conjugate of $\alpha^r$ by reciprocity. The positive and negative exponents are disjoint, giving a trace relation. The reflected summand below uses the same hypothesis.

Let $`e_r=1`$ if a shortest ordinary relation can be chosen palindromic with zero central coefficient when the degree is even, and $`e_r=0`$ otherwise. For odd degree palindromicity alone is required. Then for $k\ge3$,

~~~math
     \boxed{\displaystyle
        j(r,k)=\left\lfloor\frac{k\ell_r}{2}\right\rfloor+1
                      - e_r\mathbf1_{2\mid k\ell_r}.}                \tag{3}
~~~

The lower bound $`2j\ge k\ell_r`$ was just proved. At equality the two extremal signed exponents must both occur in every nonempty residue class. Thus there is just one class and the reflected coefficients give exactly the stated palindromic condition, including the missing exponent zero. Conversely such a relation centered at zero gives equality when $`k\ell_r`$ is even.

For the other upper bound take a shortest ordinary relation $P$, put $`s=-\lceil k\ell_r/2\rceil`$ for odd $`k\ell_r`$ and $`s=1-k\ell_r/2`$ otherwise. Add $T^sP(T^k)$ to its reflection. Since $2s$ is congruent to $-1$ or $2$ modulo $k$, the two residue classes are disjoint and avoid zero. All absolute exponents are at most $`\lfloor k\ell_r/2\rfloor+1`$. This proves (3).

## Rationality and the Abel estimate

By (3), $`j(r,k+2r)=j(r,k)+r\ell_r`$ for $k\ge3$. Hence (1) holds with

~~~math
  F_\alpha(z)=\sum_{r\in\mathcal R}
      \left(\sum_{\substack{1\le k\le2\\(k,r)=1}}z^{j(r,k)}
            +\frac{\displaystyle\sum_{\substack{3\le k\le2r+2\\(k,r)=1}}
                                  z^{j(r,k)}}{1-z^{r\ell_r}}\right).
~~~

Each numerator in the fraction has $2\varphi(r)$ terms with multiplicity. Counting terms of these progressions through $t$ gives the first line of (2), and $`(1-z)F_\alpha(z)=A_\alpha+O_\alpha(1-z)`$. Its coefficients are bounded, so the discarded tail after multiplying by $1-z$ costs $`O_\alpha(z^M)`$. The finite series has at most $q$ terms beyond $M$. This proves the second line.

## Size of the coefficient at one

With absolute constants one has, for $H\le1/100$,

~~~math
       \boxed{\displaystyle
       \frac{1}{H d\ln(2d)}\ll A_\alpha\ll\frac{\ln(2d)}{Hd}.}        \tag{4}
~~~

For every $r\le 1/(100H)$ the [ordinary binary count](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-number-of-distinct-sums) gives $`\ell_r\ll d\ln(2d)`$. Indeed at length $n=\lceil C d\ln(2d)\rceil$ the log count is at most $`n/100+2d\ln n+O(d\ln(2d))<n\ln2`$ for a large absolute $C$. Also $`\sum_{r\le x}\varphi(r)/r\gg x`$ for $x\ge1$. For instance the number of coprime ordered pairs in a square of side $\lfloor x\rfloor$ is at least $`(1-\sum_{j\ge2}j^{-2})\lfloor x\rfloor^2`$ by a union bound. Counting by the larger coordinate proves the claim. This gives the lower bound.

For the upper bound $`\ell_r\ge2d`$ by degree preservation, and $`e^{2rH}\le\ell_r+1`$ by Jensen and Parseval applied to a shortest relation. Sum $1/(2d)$ up to $\ln(2d)/(2H)$ and a constant times $e^{-2rH}$ thereafter. This proves (4).

In particular the first-collision series keeps information that can disappear in a count of the typical generator. Its residue still has a degree-dependent scale. The [two readings of an integer word](two-readings-of-one-integer-word.md) instead give the exact limiting log measure by permitting a growing digit range.
