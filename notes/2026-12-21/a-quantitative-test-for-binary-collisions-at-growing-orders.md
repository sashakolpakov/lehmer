# A quantitative test for binary collisions at growing orders

## An allowed error and the length where it matters

For a prime of bit length $n>4m^2$ take $x$ of multiplicative order at least $n$. Let $C_j$ be the probability that the difference of two independent uniform binary words of length $m$, read as polynomials starting with the constant term, is divisible by $(T-x)^j$ over the prime field. Define

~~~math
      D_k(m)=\min_{p,x} C_k/C_1^k,\qquad
      \ln\rho_k=\sup_{m\ge1}\frac{-\ln D_k(m)}m .
~~~

By the [radius theorem (2) and the finite table (4)](the-radius-of-the-series-of-minimum-collision-ratios.md), $\rho_k$ is the radius of the series with coefficients $D_k(m)$. Equivalently, let $P$ range over monic irreducible integer polynomials with constant coefficient $\pm1$ and nontorsion roots. Write

~~~math
       B_j(m;P)=-\ln\Pr\{P^j\mid f-g\text{ over }\mathbb Z\},
       \qquad \Delta_k(m;P)=B_k(m;P)-k B_1(m;P).
~~~

Then $-\ln D_k(m)=\max_P\Delta_k(m;P)$. The maximum at each length uses a finite list of factors of ternary polynomials and the identical-pair value $(1-k)m\ln 2$.

**Theorem.** Uniform exponential growth for ordinary subset sums is equivalent to the estimate

~~~math
        \boxed{\displaystyle (\ln\rho_k)_+
                =o\left(\frac1{k\ln k}\right)
             \qquad (k\longrightarrow\infty,\ k\text{ a power of two}).}       \tag{1}
~~~

One can allow a loss in the collision comparison exponential in the word length. There is no sign requirement on any individual comparison in (1).

More precisely, if uniform growth fails, there is an absolute $\epsilon>0$ and there are arbitrarily large integers $K$ for which **one polynomial and one length** give, uniformly for $K/2\le k\le K$,

~~~math
       \boxed{\displaystyle
           \frac{\Delta_k(m;P)}m
              =\big((k/K)^2+o(1)\big)\frac{\epsilon}{K\ln K}.}         \tag{2}
~~~

These comparisons hold in one prime cycle as well, by transferring the whole table at once. One of the orders is a power of two. In particular a bound $O(1/k^{1+\delta})$ for any $\delta>0$ would suffice in (1). Under growth $\rho_k<1$ eventually by the radius theorem, giving the other implication.

There is a restriction on the lengths needed in (1). For a polynomial of degree $d$ and order $k$ one need only bound the positive part of $\Delta_k(m;P)/m$ in the interval

~~~math
                  d k^{10/3}(\ln k)^{7/3}\le m\le d k^3(\ln k)^2\ln(2d).                \tag{3}
~~~

It suffices to prove the little-oh bound there, uniformly as $k$ tends to infinity through the powers of two. This follows by locating the examples in (2) inside (3). Proving (1) remains open.

## A uniform estimate at a polynomial power

Use $H_R=\ln M(R)$ and write $E_R(s)$ for the log volume of the first $s$ coefficient shifts of a monic unit polynomial $R$ minus $sH_R$. We use the following comparison in the proof. Suppose $P$ has degree $d$, no quotient of distinct roots is a root of unity, $a\ge1$ is an integer and $S=P^a$. Let $C$ be a product of cyclotomic polynomials with repetitions allowed, and put $F=SC$. Both $a$ and $C$ may vary. Suppose at widths $v$ and scales $X$ that

~~~math
      H_S=o(1),\qquad D=\deg F=o(X),\qquad X=o(v),
           \qquad E_S(v)+E_F(v)=O(X).
~~~

Then

~~~math
                    E_F(v)\ge E_S(v)-o(X).                            \tag{4}
~~~

Here and below asymptotic comparisons in these hypotheses are along any sequence satisfying them. The point of (4) is the coefficient one even at growing multiplicity.

We use the [bounded densities and common pairing (3)–(4)](ordinary-binary-sums-at-the-scalar-maximum-without-a-next-degree-hypothesis.md#a-volume-estimate-with-all-the-extra-factors-present). At width $v$ denote the optimizer for a polynomial $A$ by $\nu_A$, the measure of its folded roots by $\mu_A$ and the circle pairing by $\mathcal B$. The kernel is $V(x)=-\ln|2\sin(\pi x)|$ in turns. Write $`\|u\|^2=\mathcal B(u,u)`$. Each optimizer has mass $d_A=\deg A$, lies between zero and $v+d_A$, and satisfies

~~~math
 \begin{aligned}
   \mathcal L_A(v)
      &=\mathcal B(\nu_A,\mu_A)-\tfrac12\|\nu_A\|^2
        = v\delta_A+\tfrac12\|\nu_A\|^2
          \in[E_A(v),E_A(v)+d_A/2],
   \\ V*\nu_A&\le V*\mu_A+\delta_A,\qquad\delta_A\ge0 .
 \end{aligned}
~~~

For the constant one take zero throughout. By [cyclotomic removal (1)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#the-polynomial-comparison), $E_C(v)=O(X)$. For each fixed integer $q>1$ and $A=S,C$, the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $E_A(2qv)\le E_A(v)+o_q(X)$, where $o_q$ allows dependence on $q$. The leading constants in the following bounds are independent of $q$.

Take an odd prime $q$, let $S_q$ have the roots of $S$ raised to the $`q`$th power and let $\sigma_q$ be the pushforward of $\nu_S$ by multiplication by $q$ in turns. Let $J_q$ have at the primitive roots of order $j$ the multiplicity in $C$ of the primitive roots of order $qj$. By the [interleaving bound (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) at width $2v$,

~~~math
 \begin{aligned}
       E_{S_q}(v)&\le E_S(2qv)+ qd_S H_S\le E_S(v)+o_q(X),
       \\ (q-2)E_{J_q}(v)&\le E_C(2qv)\le E_C(v)+o_q(X).
 \end{aligned}
~~~

Indeed the first powered layer of $S$ is $S_q$ and the rest are empty. For $C$ the intermediate layers are all $J_q$ by sorting the preimage multiplicities. Also $(q-1)d_{J_q}\le d_C$.

The density $\sigma_q$ satisfies the cap for $S_q$. Summing the potential inequality at the $q$ preimages gives $`V*\sigma_q\le V*\mu_{S_q}+q\delta_S`$. Testing the maximum for $S_q$ with $\sigma_q$ then yields

~~~math
           \|\sigma_q\|^2\le 2\mathcal L_{S_q}(v)+2d_S q\delta_S
                             \le O(X)+o_q(X).
~~~

For distinct fixed primes $p,q$, the polynomials $S_p,S_q$ are coprime since their roots have different absolute logarithmic heights. The two potential inequalities followed by the folded resultant bound give

~~~math
           \mathcal B(\sigma_p,\sigma_q)
                \le d_S(p+q)(H_S+\delta_S)=o_{p,q}(X).
~~~

To compare with $C$, use $C(T)\mid C(T^q)J_q(T^q)$. Each root of order prime to $q$ is covered by the first factor, and the other roots by the second. The quotient is cyclotomic of degree $O(qD)$ and hence coprime to $S$. Pairing its root measure with $\nu_S$ costs at most $O(qD(H_S+\delta_S))=o_q(X)$ from above. The identity for the potential under substitution therefore gives

~~~math
   \mathcal B(\nu_S,\mu_C)\ge
           \mathcal B(\sigma_q,\nu_C)+
           \mathcal B(\sigma_q,\nu_{J_q})-o_q(X),
~~~

where replacing the root measures on the right costs at most $d_S(\delta_C+\delta_{J_q})=o_q(X)$.

Average over any $b$ fixed distinct primes larger than $b+2$. By the bounds on the pairings, the squared norm of the average of the $\sigma_q$ is at most $O(X/b)+o_b(X)$ for a fixed choice of the primes as a function of $b$. The squared norms of the $\nu_{J_q}$ obey the same bound by interleaving. Apply Cauchy–Schwarz to the two terms separately and let $b$ grow after the sequence limit. This gives $\mathcal B(\nu_S,\mu_C)\ge-o(X)$. Finally test $\mathcal L_F(v)$ with $\nu_S+d_C$, adding a constant density which meets the mass and cap requirements and has zero pairing. The resulting bound $\mathcal L_F(v)\ge\mathcal L_S(v)-o(X)$ proves (4) since $D=o(X)$.

## Choosing the degree and length

Assume uniform growth fails. Write $h_N$ for the smallest positive log measure of algebraic units of degree at most $N$. By the [ordinary minimum theorem](../2026-12-19/a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths), $h_N\to0$. Choose arbitrarily large $N$ with

~~~math
                     h_{\lceil N(\ln N)^{20}\rceil}\sim h_N.
~~~

Indeed at $N=2^j$ put $a_j=h_{2^j}$. We have $a_j\gg(\ln j/j)^3$ by the [degree bound (2)](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights). Through index $J$, the sum of $\ln(a_j/a_{j+\lceil 21\log_2 j\rceil})$ is $O((\ln J)^2)$, since each one-step log drop is used at most $O(\ln J)$ times. This gives the required sequence.

Take $P$ realizing $H=h_N$ with least possible degree $d$. Thus $d\to\infty$, $h_d=H$ and $1/H=O((\ln d)^3)$. No quotient of distinct roots is a root of unity. Otherwise group the conjugates with a common value of some power and take the product in each group. The products form a Galois invariant list of fewer nontorsion units with total positive log modulus $H$, contradicting the degree choice. Every factor in the degree range through $\lceil d(\ln d)^{20}\rceil$ that is monic, irreducible, a unit and nontorsion costs at least $(1-o(1))H$ in log measure.

Let $L=\ln(1/H)$ and fix a sufficiently small absolute $\epsilon>0$ as below. Take

~~~math
       K=\left\lfloor\frac{\epsilon}{HL}\right\rfloor,\qquad
       u=\min\{s\ge1:E_P(s)\le sH/K\},\qquad
       m=Ku,\qquad X=mH .
~~~

The [embedding bound (2)](the-entropy-of-the-intermediate-sum-in-a-binary-collision.md#a-finite-test-for-one-polynomial) gives $E_P(s)\le(d-1)H+(d/2)\ln(s+d)$. Thus

~~~math
              u\ll dK\ln d/H,\qquad m\le d(\ln d)^{20}
~~~

eventually, by trying $s=\lceil 2dK\ln d/H\rceil$. We have $E_P(d)\ge(d/2)\ln2-dH$ by the two-block estimate from [the proof of (6)](../2026-12-18/a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#iteration-with-several-marked-roots). The shift volume increments decrease by projection and shifting, so $E_P(s)/s$ is nonincreasing. It follows that $u>d$ and then $u\gg dK/H$ by monotonicity of $E_P$. Since $1/H\sim K\ln K/\epsilon$, the upper bound puts $m$ below the right endpoint of (3) uniformly for $K/2\le k\le K$ eventually.

The first crossing and monotonicity give $E_P(u)\sim uH/K=X/K^2$. For the lower endpoint use $u\gg dK/H\gg dH^{-4/3}L$. At $s=\lceil4dH^{-4/3}L\rceil$ the [ordinary peak and support bounds (1)](ordinary-binary-sums-at-the-scalar-maximum-without-a-next-degree-hypothesis.md#a-positive-excess-at-a-length-fixed-by-the-current-measure) apply since $H=h_d$. Comparing the first and last bounds there gives

~~~math
                 E_P(u)\ge E_P(s)\ge (c_*-o(1))dH^{-1/3}L,\qquad
                             c_*=\frac1{2\cdot12^{1/3}}.
~~~

Consequently $`m\ge(c_*-o(1))dK^2H^{-4/3}L`$. Taking $\epsilon$ sufficiently small that $`c_*\epsilon^{-4/3}>1`$ gives the lower endpoint of (3). In particular $K^2d=o(X)$.

## The simultaneous collision count

For $S=P^k$ and $K/2\le k\le K$, uniformly at all $v\sim m$,

~~~math
                  E_S(v)=((k/K)^2+o(1))X .                           \tag{5}
~~~

Indeed scaling a test density and its mass and cap by $k$ gives the exact equality $\mathcal L_S(v)=k^2\mathcal L_P(v/k)$. The [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $E_P(s)\sim E_P(u)$ for $s\asymp u$, since $d=o(E_P(u))$ and $u/d\to\infty$. Use adjacent integer widths and monotonicity for $v/k$. The error in returning from $\mathcal L$ to $E$ is $O(k^2d)=o(X)$. The same width estimate gives $E_P(m)=O(E_P(u))$, since $\ln K=O(\ln(u/d))$.

We next prove

~~~math
 \begin{aligned}
             B_1(m;P)&=mH+o(X/K),
             \\ B_k(m;P)&=mkH+((k/K)^2+o(1))X .
 \end{aligned} \tag{6}
~~~

The [projected entropy upper bound](a-quadratic-bound-for-the-cost-of-binary-collisions-at-every-order.md#all-orders-from-one-polynomial) for any polynomial $R$ of degree $b<m$ bounds its collision cost by $(m-b)H_R+E_R(m-b)+O(b)$. This proves the two upper bounds, with $O(X/K^2)$ error for the first.

For the lower bounds apply [the estimate with relative error on the excess (1)](a-quadratic-bound-for-the-cost-of-binary-collisions-at-every-order.md#the-ordinary-cost-and-the-cost-of-higher-derivatives) to the ordinary reading modulo $R=P$ or $R=S$. In either case the cost $B$ has $B/m\to0$ by the upper bound. The estimate gives a multiple $F$ of $R$ with degree $D<m$ and, writing $W=E_F(m-D)$,

~~~math
       B=mH_F+(1+o(1))W+O(mH_F e^{-c/H_F}),\qquad
       H_R\le H_F\ll B/m,\qquad
       D\ln(m/B)\ll W .                                               \tag{7}
~~~

For $R=P$ this already gives the lower bound in the first line of (6), since $H_F=O(H)$ and $K$ grows at most like $1/H$.

For $R=S$ put $C_0$ large enough that $H_F\le C_0 KH$ by (7) and the upper bound. We fix $\epsilon>0$ with $c/(C_0\epsilon)>3$. Then

~~~math
       mH_F e^{-c/H_F}\le C_0 K X e^{-3L}=o(X).
~~~

Thus $W=O(X)$, $D=o(X)$ and $m(H_F-kH)\le ((k/K)^2+o(1))X$. If $F/S$ has any nontorsion factor it contributes at least $(1-o(1))H$ by the degree choice, since $D<m$. This alone pays the desired excess in (6). Otherwise $F=SC$ with $C$ cyclotomic, allowing the constant one. At $v=m-D\sim m$, (4) and (5) give

~~~math
                   W\ge E_S(v)-o(X)=((k/K)^2+o(1))X .
~~~

This proves (6) in every case. All estimates hold on any sequence of choices $K/2\le k\le K$, giving uniformity. Subtract $k$ times the first line of (6) from the second and use $H\sim\epsilon/(K\ln K)$ to prove (2).

For contrast with the finite widths in (2), the [limiting rate estimate (9)](the-entropy-of-the-intermediate-sum-in-a-binary-collision.md#how-large-a-defect-can-persist-at-long-lengths) gives

~~~math
       \sup_P\lim_{j\to\infty}\left(\frac{\Delta_k(j;P)}j\right)_+
              \ll\sqrt{k}\exp(-\pi^2 k/(8\ln 2)).
~~~

This is much smaller than the scale in (1). The order of the supremum over polynomials and the limit over word lengths is essential to the remaining question.
