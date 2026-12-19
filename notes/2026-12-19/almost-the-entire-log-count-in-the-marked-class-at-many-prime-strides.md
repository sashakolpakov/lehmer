# Almost the entire log count in the marked class at many prime strides

We strengthen the [simultaneous witness bound](simultaneous-failure-of-the-one-class-test-at-a-single-multiplier.md) to a constant fraction of the original log count on the marked sites. At large orders the fraction tends to one. The estimate compares **two** strides at a time. At each pair, two small binary counts force algebraic lifts of their common power to agree. A large loss of possible values in the marked class then forces a drop of algebraic degree. One field has to accommodate all these drops together.

## The finite bound

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, and $x\in\mathbb F_p^\times$ of order $m\ge n$. An integer $q\ge2$ is eligible if $x^q$ has order at least $n$. Write

~~~math
 \begin{aligned}
 B_v(z)&=\left\{\sum_{i=0}^{v-1}b_i z^i:b_i\in\{0,1\}\right\},
      \qquad S_q=\ln|B_n(x^q)|,\qquad \rho_q=S_q/n,
 \\ T_q&=\left\{\sum_{i=0}^{n-1}b_{qi}x^{qi}:
    b_i\in\{-1,0,1\},\quad \sum_{i=0}^{qn-1}b_i x^i=0\right\},
      \qquad \tau_q=\ln|T_q|.
 \end{aligned}
~~~

Use $J=\ln n$, $L=\ln J$ and $U=(J/L)^{3/4}$. All assertions are for sufficiently large $n$.

**Theorem 1.** There is an absolute $C>0$ such that among all eligible **primes** $q\le JU$ we have

~~~math
 \boxed{\displaystyle
   \tau_q\ge S_q\left(1-\frac{C}{q-1}
             \min\left\{\frac1{\rho_q},
                 \frac{J\rho_q^{1/3}}{\ln(1/\rho_q)}\right\}\right)
        \ge S_q\left(1-\frac{C' U}{q-1}\right)}                       \tag{1}
~~~

apart from a set $\mathcal B$ satisfying

~~~math
          \prod_{q\in\mathcal B\setminus\{k\}}(q-1)\le n/J
                 \qquad(k\in\mathcal B).                              \tag{2}
~~~

In particular the log product of the exceptional primes is at most $J+O(\ln J)$. If there is any exception, **any** one of them can be the distinguished index $k$ in (2).

**Corollary.** Fix $0<\epsilon\le1$. For every $m\ge n$, at least $\gg_\epsilon J/L$ distinct eligible integers $q$ satisfy

~~~math
       \boxed{\displaystyle
          68\le q\le(1+\epsilon)J,\qquad
          \tau_q\gg_\epsilon S_q\gg n(L/J)^3 .}                       \tag{3}
~~~

If $m\ge (1+\epsilon/2)nJ$, one can take all of them prime and strengthen the bound to

~~~math
                      \tau_q\ge\left(1-O_\epsilon(U/J)\right)S_q .     \tag{4}
~~~

At every order $m\ge n$, the same prime and near-full conclusion (4) holds with the upper limit $(2+\epsilon)J$.

Thus there are many distinct marked sums, including nonzero ones. No fixed stride is supplied. The rate $S_q/n$ in the worst case is still unknown to have a positive lower bound.

## The cost of a small marked set

At any stride, peeling one class at a time gives

~~~math
        q S_q\le \ln |B_{qn}(x)|+(q-1)\tau_q,\qquad
        (q-1)(S_q-\tau_q)\le \ln p-S_q .                              \tag{5}
~~~

Indeed form the sum $\sum_{j=0}^{q-1} x^j a_j$ with the $a_j$ independently in $B_n(x^q)$. Fix its value and reveal the $a_j$ in order. With all preceding coordinates fixed, differences between two completions, divided by $x^j$, put the difference between their current coordinates in $T_q$. The degree after the shift is below $qn$ and the digits are signed. Comparison with one completion leaves at most $|T_q|$ choices. The last coordinate is determined. This proves (5).

We will need the following estimates at any eligible stride with $\rho_q$ sufficiently small. There exists a nontorsion algebraic unit $\beta_q$ reducing to $x^q$ such that, with $H_q=\ln M(\beta_q)$ and $d_q=\deg\beta_q$,

~~~math
   \boxed{\displaystyle
          H_q\le\rho_q,\qquad
          d_q\ll \frac{n\rho_q^{4/3}}{\ln(1/\rho_q)} .}                \tag{6}
~~~

For the joint choice of these bounds use the [one in sixty-eight estimate](the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime). In its proof the unit is a root of a factor of $F$, of degree $f$ for the entire polynomial. The [remainder bound (5) and final inequality there](the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#keeping-the-gain-from-overlapping-windows) give

~~~math
       \ln|B_n(\beta_q)|\le S_q+f/100,\qquad
                              n H_q+0.38 f\le S_q .
~~~

In particular $d_q\le f\ll n\rho_q$ and the native log count is $O(n\rho_q)$. The [degree-uniform fourth-root bound (1)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) gives

~~~math
        n\rho_q\gg d_q^{3/4} n^{1/4}
                            \big(\ln(n/d_q)\big)^{3/4}
~~~

by bounding the largest atom of the ordinary binary sum. This proves (6).

## Matching a pair of lifts

Fix a large absolute constant $A$. Call a stride small in rate if $\rho_q\le 1/(AU)$. For all eligible strides of small rate up to $JU$, choose the lifts in (6). Then

~~~math
             d_q\ll A^{-4/3}n/J,\qquad H_q\le 1/(AU).                  \tag{7}
~~~

Indeed $U^{4/3}=J/L$ and $\ln(AU)\gg L$. Choose $A$ large enough that $d_q\le n/(100J)$ in (7).

For any two such strides $q,k$ the algebraic units

~~~math
                          \beta_q^k,\qquad \beta_k^q                    \tag{8}
~~~

are conjugate. Moreover the discriminant of their common minimal polynomial is prime to $p$.

To see this, each minimal polynomial in (8) vanishes at $x^{qk}$ modulo $p$. Each has degree at most $n/(100J)$ and log measure at most $J/A$, using $\ln M(\beta^r)\le r\ln M(\beta)$. For a squarefree monic integer polynomial $P$ of degree $D$ the Vandermonde determinant gives

~~~math
             \ln|\mathop{\rm disc} P|
                    \le D\ln D+2(D-1)\ln M(P).                        \tag{9}
~~~

In fact the row at $z$ has norm at most $\sqrt D\max(1,|z|)^{D-1}$. Apply (9) to the product of the distinct minimal polynomials among (8), taking each just once. Since $D\le n/(50J)$ and $\ln M(P)\le 2J/A$, the right side is less than $(n-1)\ln2<\ln p$. Thus the product has no repeated root modulo $p$, which proves both claims.

## How the marked class detects the degree drop

Suppose also that $(q,k)=1$ and that

~~~math
                          \mathbb Q(\beta_k)=\mathbb Q(\beta_k^q).
~~~

Replace $\beta_k$ by a conjugate to arrange $\gamma=\beta_q^k=\beta_k^q$. The prescribed reductions remain available since conjugating a generator transports its reduction map. We now have $\beta_k\in\mathbb Q(\gamma)\subseteq\mathbb Q(\beta_q)$. In a reduction of $\beta_q$ to $x^q$, the image of $\beta_k$ must equal $x^k$. Here are the details. The index of $\mathbb Z[\gamma]$ in the integers of $\mathbb Q(\gamma)$ is prime to $p$, since its square divides the discriminant in (9). Thus $\beta_k=R(\gamma)/b$ for an integral polynomial $R$ and $p\nmid b$. The reduction of $\beta_k$ to $x^k$ shows $R(x^{qk})=b x^k$ modulo $p$, and the same identity applies when reducing via $\beta_q$. One may extend either reduction to the field's ring of integers by taking a prime above its kernel.

Choose integers $a,b'$ with $a q+b'k=1$ and set

~~~math
                \alpha=\beta_q^a\beta_k^{b'} .
~~~

This is a unit reducing to $x$, with $\alpha^q=\beta_q$ and $\mathbb Q(\alpha)=\mathbb Q(\beta_q)$. Consequently $\ln M(\alpha)=H_q/q$. By counting in the embeddings,

~~~math
         \ln |B_{qn}(x)|\le\ln |B_{qn}(\alpha)|
                      \le n H_q+d_q\ln(C_0 qn).
~~~

Indeed each embedding at $z$ bounds the modulus of a sum by $qn\max(1,|z|)^{qn}$. Subdivide the enclosing boxes into cells of side $1/3$ on real and complex coordinates, counting each conjugate pair as two coordinates. Two distinct integral sums cannot occupy one cell since their difference has nonzero integral norm. By (5)–(6) and $q\le JU$,

~~~math
      (q-1)(S_q-\tau_q)\le d_q\ln(C_0 qn)
             \ll S_q\,\frac{J\rho_q^{1/3}}{\ln(1/\rho_q)}.            \tag{10}
~~~

This is the bound at the **original** width $n$ of the marked class. The longer interval of $qn$ sites is used in (5).

When $\rho_q>1/(AU)$, one has
$1/\rho_q\ll_A J\rho_q^{1/3}/\ln(1/\rho_q)$ by monotonicity. Thus (5) alone yields the first estimate in (1) there. For small rates (5) also supplies the first entry in the minimum, and (10) supplies the other whenever the paired power preserves degree. The minimum is always $O(U)$ by splitting at $1/U$.

Choose the absolute constant in (1) accordingly, and let $\mathcal B$ consist of the eligible primes in range violating the first inequality. Each is small in rate, and for any $k\in\mathcal B$ we have proved

~~~math
               \mathbb Q(\beta_k^q)\ne\mathbb Q(\beta_k)
                         \quad(q\in\mathcal B,\ q\ne k).              \tag{11}
~~~

## Counting all prime degree drops in a single field

For any nonzero algebraic number $\beta$ of degree $d$ and any finite set of primes $\mathcal Q$ such that $\mathbb Q(\beta^q)\ne\mathbb Q(\beta)$ at each $q\in\mathcal Q$,

~~~math
                    \prod_{q\in\mathcal Q}(q-1)\le d .                \tag{12}
~~~

Let $E=\mathbb Q(\beta)$. Put in $\mathcal Q_1$ all $q\in\mathcal Q$ for which $E$ contains a primitive $`q`$th root of unity. Then $E$ contains the cyclotomic field $F$ of conductor dividing $M=\prod_{q\in\mathcal Q_1}q$ obtained by adjoining a primitive $`M`$th root of unity. Its degree is $\prod_{q\in\mathcal Q_1}(q-1)$.

Process the remaining primes one by one by replacing the current generator $z$ by $z^q$, starting at $\beta$. At the step for $q$, the degree still drops. Indeed there were two distinct conjugates of $\beta$ with equal $`q`$th powers. Their quotient had order $q$, which is unchanged by the earlier powerings. No current field contains a primitive $`q`$th root of unity since even $E$ did not.

The extension $\mathbb Q(z)/\mathbb Q(z^q)$ therefore has degree exactly $q$. If its degree were $1<r<q$, the product $v$ of the $r$ conjugates over the lower field would satisfy $v^q=(z^q)^r$. Bézout applied to $r,q$ would give a $`q`$th root of $z^q$ in the lower field. Dividing $z$ by this root would give a nontrivial $`q`$th root of unity in the upper field. This proves the degree assertion. The extension is also nonnormal, since the full set of roots of $X^q-z^q$ would again supply a primitive $`q`$th root of unity.

If $F$ is in the current field it must remain in the lower one. Otherwise adjoining $F$ to the lower field would generate the whole upper field by primality of the degree, making the extension Galois because $F/\mathbb Q$ is Galois. Hence $F$ persists throughout, proving even

~~~math
              d\ge\prod_{q\in\mathcal Q_1}(q-1)
                       \prod_{q\in\mathcal Q\setminus\mathcal Q_1}q .
~~~

Apply (12) to (11) and use (7) for $d_k$ to get (2). Returning to the product of primes, allowing the distinguished index and multiplying by the factors $q/(q-1)$ costs at most $(JU)^2$ by using every integer from two through $\lfloor JU\rfloor$ in the telescoping product. This proves Theorem 1.

## The number of usable strides at every order

For all eligible strides the [all-prime support bound (2)](the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) and the [degree estimate (1)](abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate) give $S_q\gg n(L/J)^3$. The degree estimate applies with the rational subfield alone. Bounded degrees are harmless by coefficient finiteness, and the bound decreases eventually with degree.

Set

~~~math
        a=\epsilon J/8,\quad b=(1+\epsilon/2)J,\quad
                       K=(1+\epsilon)J .
~~~

If $m\ge bn$ then all primes in $[a,b]$ are eligible. By the [prime number theorem](https://arxiv.org/abs/2204.01980), their log product is $(1+3\epsilon/8+o(1))J$. Theorem 1 eliminates at most $J+O(L)$ from this sum and each prime contributes $O(L)$. All remaining primes satisfy (4), proving the large-order assertion. For the bound with upper limit $(2+\epsilon)J$, if $m<(2+\epsilon)nJ$ the ineligible primes all divide $m$ and so cost at most $\ln m\le J+O(L)$ in addition to the same exceptional cost. If $m\ge(2+\epsilon)nJ$ there are no ineligible primes in the interval. In either case the primes in $[a,(2+\epsilon)J]$ have log product $(2+7\epsilon/8+o(1))J$, proving the claim.

### Keeping the shorter interval

Here we prove (3) for $m<bn$, using the [choice of eligible integers at short orders](simultaneous-failure-of-the-one-class-test-at-a-single-multiplier.md#handling-shorter-orders-and-ineligible-choices-of-the-stride) and retaining a fixed fraction of their actual log counts.

Write $A=m/n$ and $g=\gcd(m,q)$ for an eligible $q$ in $[a/2,K]$. For any fixed $\eta>0$, we have

~~~math
        \frac{A}{qg}\le1-\eta
                 \quad\Longrightarrow\quad \tau_q\ge(\eta/2)S_q       \tag{13}
~~~

when $0<\eta<1$. Otherwise (5) yields

~~~math
          S_q\le\frac{\ln p}{q(1-\eta/2)} .
~~~

The rate is small, and the [one in sixty-eight bound](the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) gives a lift with $d_q\ll S_q$ and $H_q\le S_q/n$. Since $\beta_q^{m/g}-1$ has nonzero norm divisible by $p$,

~~~math
       \ln p\le d_q\ln2+(m/g)H_q
          \le o(n)+\frac{A}{qg(1-\eta/2)}\ln p ,
~~~

which proves (13).

If $A<a$, the primes in $[2a,K]$ have log product $(1+3\epsilon/4+o(1))J$, while $\ln m\le J+O(L)$. Thus $\gg_\epsilon J/L$ of them do not divide $m$. They are eligible and satisfy $A/(qg)\le1/2$.

Finally suppose $a\le A<b$. Take $c=\lceil32/\epsilon\rceil$. If $m$ has a prime divisor at most $c$, all its multiples $q$ in $[3A/4,A]$ are eligible with $A/(qg)\le 2/3$. There are $\gg_\epsilon J$ of them. Otherwise $c$ is coprime to $m$. Use the $\gg_\epsilon J/L$ primes $\ell$ in

~~~math
                         (b+K)/(2c)\le\ell\le K/c .
~~~

These are all below $a$. For $\ell\nmid m$ take $q=c\ell$, which is eligible and has $A/(qg)\le2b/(b+K)<1$. For $\ell\mid m$ use the largest multiple $q$ of $\ell$ at most $A$. Then $A/2<q\le A$, which implies eligibility and $A/(qg)\le2/\ell$. The selected integers are distinct since the product of two of these primes exceeds $K$ for large $n$. Applying (13) with $\eta$ depending only on $\epsilon$ proves (3).
