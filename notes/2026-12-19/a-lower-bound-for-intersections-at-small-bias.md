# A lower bound for intersections at small bias

Let $x$ be any nonzero element of a prime field $\mathbb F_p$, and use the first $n\ge2$ powers starting at one. Write $Y$ for the number of distinct binary sums, $M=\ln Y$, $h=M/n$ and $L=\ln(1/h)$. No order condition or relation between $p$ and $n$ is needed.

Form two independent random subsets $A,B$ of the positions, selecting each position independently with probability $0<t<1/2$. Write $E$ for equality of their sums. As in the [finite intersection test](the-intersection-of-two-random-subsets-with-the-same-sum.md#a-finite-comparison), put

~~~math
      q=2t(1-t),\qquad
      R(q)=\frac1q\left(\frac{\mathbb E(|A\cap B|\mid E)}{nt^2}-1\right).
~~~

**Theorem.** For each fixed $0<\lambda_0<1/2$, uniformly for $0<q\le\lambda_0 h$,

~~~math
 \boxed{\displaystyle
       \ln^+\!\frac1{R(q)}\le
           2\frac qh L+C_{\lambda_0}\ln\left(2+\frac qh L\right).}      \tag{1}
~~~

Here $\ln^+ v=\max(0,\ln v)$. In particular for every fixed $0<\lambda<1/2$, as $h\to0$ we have

~~~math
                         R(\lambda h)\ge h^{2\lambda+o(1)} .
~~~

For every $\epsilon>0$ we can thus choose a fixed $c_\epsilon>0$ giving $R(c_\epsilon h)\ge h^\epsilon$ at every sufficiently small $h$. At larger biases the following estimate still applies, even with the powers replaced by **any list of steps** in the prime field. Use $h,M$ for the same log counts at the chosen list. Then

~~~math
       R(q)\ge \tfrac12\big(h+\ln(1-q)\big)_+^2
                      \qquad(0\lt q<1/2).
~~~

At the critical point $q_0=h/(1+h)$ this gives $R(q_0)\ge(1/8-o(1))h^4$ as $h\to0$. The power bounds allow decay to zero. We explain at the end why a constant bound at one small fixed multiple of $h$ would resolve a question about sets of positions with distinct subset sums.

## An entropy bound for an arbitrary distribution of frequencies

Use $U$ for uniform probability on the frequencies $\xi\in\mathbb F_p$. For any distribution $\nu$ on them put

~~~math
     D=D(\nu\Vert U),\qquad
     d=\mathbb E_\nu\frac1n\sum_{j=0}^{n-1}
                     (1-\cos(2\pi\xi x^j/p)).
~~~

For a set of sites $J$ let $\Lambda_J$ be the lattice of integer relations on those sites. With Euclidean covolumes in the real spans, $\det 0=1$, use

~~~math
     B_v(J)=\min_{A'\subseteq\Lambda_J}
           \big((|J|-\mathop{\mathrm{rank}} A')v+\ln\det A'\big),\qquad
     u=\ln\sqrt2,\qquad B_*=B_u([0,n)).
~~~

The minimum is over sublattices. By the [projected cube bound](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube), $`B_*\ge M/2`$.

Suppose $0<d<1$ and put $a=\ln(1/d)$. For $a$ sufficiently large we claim

~~~math
 \boxed{\displaystyle
     D\ge B_*\left(1-C\frac{\ln a}{a}\right)
                           \min\left(1,\frac aL\right).}               \tag{2}
~~~

The constant is absolute. In particular for $0<\gamma<1$ fixed, as $h\to0$ the fraction of frequencies with mean cosine at least $1-h^\gamma$ is at most $`\exp(-(\gamma-o(1))B_*)`$. Take the uniform law on that set. If $d=0$ only the zero frequency occurs, so $`D=\ln p\ge B_*`$ by testing the full kernel of index $p$.

### Shortening the window and selecting sites

Let $b$ be the largest number of positions on which all binary sums are distinct. By the [bound using translates of one independent set](one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#using-all-translates-of-one-independent-set), the logarithmic moment generating function of the mean cosine under $U$ is at most $2v^2/b$ at argument $v$. Comparing $\nu$ to the exponential tilt gives

~~~math
                     D\ge v(1-d)-2v^2/b,
                \qquad D\ge b(1-d)^2/8 .                             \tag{3}
~~~

Thus $b\ll D$ in the claimed range.

Set $m=n-\lfloor n/a\rfloor$. Average the images of $\nu$ under multiplication by $x^j$ for $0\le j\le n-m$, and call the result $\bar\nu$. These maps permute the frequencies, so $D(\bar\nu\Vert U)\le D$ by convexity. For every $i\in[0,m)$ we then have

~~~math
          \mathbb E_{\bar\nu}(1-\cos(2\pi\xi x^i/p))
                         \le nd/(n-m+1)\le ad .                       \tag{4}
~~~

The cost on this shorter window satisfies

~~~math
                   B_u([0,m))\ge (m/n)B_* .
~~~

Indeed the cost is submodular on sets of sites by the [lattice sum and intersection argument](the-probability-of-completing-a-binary-tail-to-a-prescribed-residue.md#the-contribution-of-the-earlier-bits). Translation inside the word preserves relations, so the increments on consecutive intervals are nonincreasing.

Choose an inclusion-maximal set $I\subseteq[0,m)$ with zero largest-rank minimizing lattice at threshold $u$. The [greedy set bound (2)](one-set-of-sites-for-all-larger-alphabets.md#choosing-the-sites) and the [extension inequality (5)](one-set-of-sites-for-all-larger-alphabets.md#adjoining-all-the-rows) give

~~~math
       l=|I|\ll b,\qquad B_u([0,m))\le B_v(I)+ne^{-2v}
                                     \qquad(v\ge\ln2).                \tag{5}
~~~

In particular $l\ll D$. At $v=(L+\ln a)/2$ the last error is $M/a$, so

~~~math
                         B_v(I)\ge (1-3/a)B_* .                       \tag{6}
~~~

### A Gaussian estimate retaining the leading coefficient

Set $s=a/2-2\ln a$, $\sigma=e^{a/2}/a$, so $\sigma e^{-s}=a$. For sufficiently large $a$ we show

~~~math
                          B_s(I)\le (1+C/a)D .                         \tag{7}
~~~

Consider the positive function

~~~math
      W(\xi)=\prod_{i\in I}\sum_{j\in\mathbb Z}
                   e^{-2\pi^2\sigma^2(\xi x^i/p-j)^2}.
~~~

Keeping one nearest integer in each factor gives $\mathbb E_{\bar\nu}\ln W\ge -Cl/a$ by (4), since $`1-\cos(2\pi y)\ge 8\mathop{\mathrm{dist}}(y,\mathbb Z)^2`$ and $\sigma^2 ad=1/a$. The entropy inequality and Poisson summation give

~~~math
  -D-Cl/a\le \ln\mathbb E_U W
      =-l\ln(\sqrt{2\pi}\sigma)+\ln\Theta_{\Lambda_I}(\sigma),
   \qquad \Theta_J(v)=\sum_{z\in J}e^{-\|z\|^2/(2v^2)} .
~~~

For the equality, orthogonality retains precisely the Fourier indices belonging to $\Lambda_I$.

Let $A'$ minimize at $s$ in $\Lambda_I$ with rank $l-k$ and write $\Gamma$ for the orthogonal projection of $\Lambda_I$ off its span. The lattice $A'$ is primitive in $\Lambda_I$ since saturation cannot increase the cost and a proper enlargement at the same rank strictly decreases it. Each of $e^{-s}\Gamma$ and $e^s(A')^\vee$, with the dual taken in the span, has every sublattice of determinant at least one by the [minimizer comparison](a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-volume-bound). For the first lattice lift a basis of a sublattice and adjoin $A'$. For the second compare $A'$ to the kernel of an orthogonal quotient and use duality.

The [Gaussian quotient estimate (3)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) and Poisson summation on $A'$ yield

~~~math
      \mathbb E_U W\le
          \frac{\Theta_{(A')^\vee}(1/(2\pi\sigma))\,
                      \Theta_\Gamma(\sigma)}
               {(\sqrt{2\pi}\sigma)^k\det A'} .
~~~

By the stable Gaussian bound (2) at the same link,

~~~math
   \ln\Theta_{(A')^\vee}(1/(2\pi\sigma))
       =\ln\Theta_{e^s(A')^\vee}(1/(2\pi a))\le Cl e^{-c a^2},
   \qquad
   \Theta_\Gamma(\sigma)=\Theta_{e^{-s}\Gamma}(a)\le a^k e^{Ck}.
~~~

For the latter inequality apply the bound at one, then use that $v^{-k}\Theta_J(v)$ is nonincreasing for a lattice of rank $k$, by Poisson summation on its span. Here $\Gamma$ has rank $k$ since $\Lambda_I$ has finite index in $\mathbb Z^I$.

Since $\sigma=a e^s$, the resulting upper bound on $\ln\mathbb E_U W$ is $-B_s(I)+Ck+Cl e^{-c a^2}$. Integrality gives $ks\le B_s(I)$. Absorb the term $Ck$ using $s\gg a$, and use $l\ll D$ from (3) and (5). This proves (7).

### Comparing the two scales

The function $w\mapsto B_w(I)$ is nondecreasing and concave on $[0,\infty)$, being a minimum of affine functions of nonnegative slopes. It vanishes at zero. Thus (6) and (7) imply

~~~math
           D\ge (1-C/a) B_*\min\left(1,
                           \frac{a-4\ln a}{L+\ln a}\right).
~~~

If $L\ge a$, the fraction is at least $(a/L)(1-5\ln a/a)$. If $L\le a$, it is at least $1-5\ln a/a$. This proves (2).

## Returning to the intersection

Use the [collision formula (3)](the-intersection-of-two-random-subsets-with-the-same-sum.md#proof-of-the-comparison). At uniform frequency put $d_j=1-\cos(2\pi\xi x^j/p)$, $C(q)=\Pr(E)=\mathbb E_U\prod_j(1-q d_j)$ and take $\nu$ with density $\prod_j(1-q d_j)/C(q)$ relative to $U$. Every weight is positive, so $d>0$. We have

~~~math
       R(q)=\mathbb E_\nu\frac1n\sum_j\frac{d_j}{1-q d_j}\ge d,
       \qquad D\le-\ln C(q)\le -n\ln(1-q).
~~~

The last inequality retains the event of matching every bit.

For any fixed $0<\eta<1$, if $`D/B_*\le1-\eta`$ then (2) gives

~~~math
       \ln^+(1/d)\le (D/B_*)L+C_\eta\ln(2+(D/B_*)L).                  \tag{8}
~~~

Indeed for $a$ large enough in terms of $\eta$, the minimum in (2) must use $a/L$. Then $`a\le (D/B_*)L+C\ln a`$, so first $`a\le2(D/B_*)L`$ and then (8). Bounded $a$ is covered by increasing the constant.

For $q\le\lambda_0 h$ and $h$ sufficiently small in terms of $\lambda_0$, we have

~~~math
              D/B_*\le 2(q/h)(1+O(q))\le1-\eta
~~~

for some fixed $\eta>0$. The contribution from $O(q)$ to the first term of (8) is bounded because $hL$ is bounded. This proves (1) in this range.

## A separate estimate from the Fourier matrix of the distinct sums

For any list of $n$ steps in the prime field define $d_j$ and $d$ by using those steps in place of $x^j$. For **any** probability $\nu$ on frequencies we have

~~~math
     \boxed{\displaystyle
          M\le D+n\ln\big(1+\sqrt{d(2-d)}\big).}                       \tag{9}
~~~

Choose one binary representative $b$ for each distinct sum and let $F$ be the matrix of characters of these sums on all frequencies. Its $Y$ rows are orthogonal of squared length $p$, so $`\|F\|_{\rm op}=\sqrt p`$. For positive weights $w_\xi$ put

~~~math
          T=F\mathop{\mathrm{diag}}(\sqrt{\nu(\xi)}\,w_\xi).
~~~

Write $`\|T\|_*`$ for the sum of its singular values. Testing against $F$ and applying Jensen under $\nu$ gives

~~~math
    \sqrt p\,\|T\|_*\ge \mathop{\mathrm{tr}}(F^*T)
       = Y\sum_\xi\sqrt{\nu(\xi)}\,w_\xi
       \ge Y\sqrt p\,\exp\big(-D/2+\mathbb E_\nu\ln w_\xi\big).
~~~

Indeed the middle sum is the expectation of $w_\xi/\sqrt{\nu(\xi)}$ on the support of $\nu$.

For the upper bound let $\theta_j$ be the phase at step $j$ and frequency $\xi$, in radians. Write $c_j=\cos(\theta_j/2)$ and $s_j=\sin(\theta_j/2)$. Then

~~~math
       F_{b,\xi}= e^{\mathrm i\sum_j\theta_j/2}
                        \prod_j(c_j+\mathrm i(2b_j-1)s_j).
~~~

Expanding gives one rank-one term per subset $J$ of positions. Its row factor has Euclidean norm $\sqrt Y$. Its column factor after inserting the weights has squared norm $\mathbb E_\nu w_\xi^2\prod_{j\in J}s_j^2\prod_{j\notin J}c_j^2$. Since the nuclear norm of a rank-one term is the product of these norms, the triangle inequality and weighted Cauchy–Schwarz give, for any $v>0$,

~~~math
         \|T\|_*^2\le Y(1+v)^n\,
                    \mathbb E_\nu w_\xi^2\prod_j(c_j^2+s_j^2/v).
~~~

Here the sum of the Cauchy–Schwarz weights $v^{|J|}$ is $(1+v)^n$. Choose $w_\xi$ to make the expression in the expectation identically one. Comparing the bounds gives

~~~math
 \begin{aligned}
       M-D&\le n\ln(1+v)+\sum_j\mathbb E_\nu\ln(c_j^2+s_j^2/v)
           \\ &\le n\ln\big((1+v)(1-d/2+d/(2v))\big).
 \end{aligned}
~~~

The last line uses $s_j^2=d_j/2$ and concavity. Minimizing in $v$ gives (9), with limiting choices at zero and two.

Applying (9) to the collision law gives the stronger finite estimate

~~~math
        R(q)\ge d\ge
                  \tfrac12\left(\exp\left(h+\frac{\ln C(q)}n\right)-1\right)^2
                 \ge \tfrac12\big(h+\ln(1-q)\big)_+^2 .              \tag{10}
~~~

Indeed $D\le-\ln C(q)$, $C(q)\ge e^{-M}$ by Cauchy–Schwarz, and $C(q)\ge(1-q)^n$. At $q\le h/2$ one has $-\ln(1-q)\le h/(2-h)\le h/(2-\ln2)$, completing (1) when $h$ stays bounded below. At the critical point use $h-\ln(1+h)\sim h^2/2$.

## What would give a constant lower bound

For powers as at the beginning, on any family with $h\to0$, the following two assertions are equivalent.

* For all sufficiently small $h$ there is a choice of $q\asymp h$ with $R(q)\gg1$.
* The largest number $b$ of positions with distinct subset sums satisfies $b\gg M$.

All constants are uniform in the family. The second assertion gives the first at $q=ch$ for a sufficiently small fixed $c$ by the [finite comparison (2)](the-intersection-of-two-random-subsets-with-the-same-sum.md#a-finite-comparison).

In the other direction retain a random mask of positions independently with probability $2q$. The probability of a collision of two independent fair binary sums on this mask, averaged over the mask, equals $C(q)$ by the law of the differences. For a fixed mask of size $m$, its log support is at most $b(1+\ln(1+m/b))$ by the [shattering bound](one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#from-the-independent-set-to-the-full-support). Jensen and the reciprocal support bound on the collision probability give

~~~math
             -\ln C(q)\le b\big(1+\ln(1+2qn/b)\big).
~~~

But $D\le-qnd-\ln C(q)$ by $\ln(1-qd_j)\le-qd_j$, and $d\ge (1-2q)R(q)$ by the collision formula. Hence

~~~math
        qn(1-2q) R(q)\le b\big(1+\ln(1+2qn/b)\big).
~~~

At $q\asymp h$, the right side is $o(M)$ on any subsequence with $b/M\to0$. This proves the equivalence. The [all-prime estimate](removing-cyclotomic-factors-by-iterating-the-cheapest-interior-layer.md#statement) for $b$ still has a logarithmic loss, and (1) does not remove it.
