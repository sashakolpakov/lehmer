# Counting all affine slopes with large overlap

## A test at half the set

Use [minimizing sequences at the Abel parameter](sharp-affine-overlaps-and-the-poisson-kernel-at-the-abel-minimum.md#a-test-using-a-single-intersection) $`0<t\le1/24`$. Thus $`|W|,p/|W|,\mathop{\mathrm{ord}}_p(x)`$ tend to infinity and with $S=W+xW$,

~~~math
       t^2\sum_{l\ge1}(1-t)^{l-1}
                \ln\frac{|S-x^l S|}{|W|}\longrightarrow G(t),
~~~

the smallest limiting value. At each prime allow **all** nonzero slopes, independently choosing the best translation for each. Put

~~~math
              I(y)=\max_b\frac{|W\cap (yW+b)|}{|W|}.
~~~

For $s>0$ let $`N_s(t)`$ be the supremum of the lengths of lists $`y_1,\ldots,y_n`$ on such sequences for which

~~~math
       \liminf I(y_i)\ge e^{-s}\quad(1\le i\le n),\qquad
       \mathop{\mathrm{ord}}_p(y_i/y_k)\to\infty\quad(i\ne k).
~~~

The slopes may vary with the prime. The pair condition keeps different rotations of bounded order from counting separately. It does not prescribe a relationship with $x$.

**Theorem.** Uniform exponential growth of binary subset sums is equivalent to boundedness of $`N_{\ln2}(t)`$ along some sequence $t\downarrow0$. Under growth it is bounded for all $`0<t\le1/24`$. Under failure, for each fixed $s>0$ and all sufficiently small $t$,

~~~math
               \boxed{\displaystyle N_s(t)=
                        1+2\left\lfloor \frac{s}{H_t}\right\rfloor,}  \tag{1}
~~~

where $`H_t`$ is the smallest log measure at the Abel minimum. In particular $`N_{\ln 2}(t)`$ tends to infinity under failure. For all sufficiently small absolute $s>0$, (1) holds unconditionally at **every** allowed $t$. For each fixed $s>0$ we have unconditionally

~~~math
        N_s(t)\le \left(\frac{8s}{9}+o(1)\right)
                \left(\frac{\ln(1/t)}{\ln\ln(1/t)}\right)^3
                    \qquad(t\downarrow0).                            \tag{2}
~~~

The uniform constant bound remains open. The result at half the set reduces the issue to finding a bound independent of $t$ on the number of affine maps that can send at least half of $W$ back into $W$, with the indicated condition on slope ratios.

## Why the slope belongs to the same field

On a subsequence lift the minimizing inputs to a single Abel minimizing unit $\alpha$ of degree $d$. Write $K=\mathbb Q(\alpha)$, $`u_i=\ln|\sigma_i\alpha|`$, $`H=\sum_i(u_i)_+`$, $`f(l)=\sum_i\ln(1+e^{l u_i})`$ and $B=f(1)$. By [coefficient saturation (4)](sharp-affine-overlaps-and-the-poisson-kernel-at-the-abel-minimum.md#an-inclusion-at-two-different-lags),

~~~math
                   \ln\frac{|S-x^l S|}{|W|}\to B+f(l)
                                  \quad(l\ge1).                      \tag{3}
~~~

We first deduce $`\ln(|S|/|W|)\to B`$. The simultaneous lift preserves both $`|S|`$ and $`|S-xS|`$. Apply [Conlon and Lim, Theorem 1.2](https://arxiv.org/pdf/2508.18586#page=3) first to the lifted $W$ with multiplier $\alpha$, then to the lifted $S$ with multiplier $-\alpha$. Both successive log ratios are at least $B-o(1)$, and their sum tends to $2B$ by (3).

For each listed $y$, take a translate so that $U\subset W$, $yU+b\subset W$ and $`|U|=I(y)|W|`$, which is possible by taking the preimage of the intersection. Then $`|W+yW|\ll_s e^{O(B)} |W|`$. Indeed Ruzsa's triangle inequality through $yU$ gives

~~~math
           |W+yW|\le \frac{|W-yU|\,|yU+yW|}{|U|}
                       \le\frac{|W-W|\,|W+W|}{|U|}.
~~~

Both factors are $`O_B(|W|)`$ by the [doubling argument](abel-averages-of-four-dilates-in-prime-cycles.md#rectifying-several-powers-at-once).

Apply the [common field construction](the-multipliers-of-small-cost-at-a-four-dilate-minimum.md#a-common-field-for-every-multiplier-of-bounded-cost). We spell out the hypotheses here since the optimization has changed. As $d\ln2\le B\le d\ln2+H$ and $`H<1/2`$, the covering rank is at most $d$. It is at least $d$ since the irreducible polynomial for $x$ has degree $d$. If the construction obtained a different fixed irreducible polynomial along a subsequence, its resultant with the original one would be a fixed nonzero integer divisible by infinitely many primes. Thus the matrix for $x$ is irreducible, and the progression half-lengths are comparable. Only boundedness of $`|W+yW|/|W|`$ is needed to represent $y$ by a commuting rational matrix from a fixed finite list. Pass to a subsequence to fix all the lifts $\beta\in K^\times$ of the listed slopes. For each fixed $l$, rectifying to sufficient width now preserves all mixed sums on $U$ with multipliers $\alpha$, $\alpha^l\beta$ and their product, by the same denominator clearing. The list of slopes is finite but otherwise arbitrary.

## Using the two directions of an overlap

Write $(\beta)=\mathfrak n/\mathfrak d$ with coprime integral ideals. Put $A=\ln N\mathfrak n+\ln N\mathfrak d$, $`v_i=\ln|\sigma_i\beta|`$ and $h(\beta)$ equal to its absolute logarithmic Weil height. Thus $`2d h(\beta)=A+\sum_i|v_i|`$. The containment

~~~math
          (U+xU)-x^l y(U+xU)
                     \subseteq x^l(1+x)b+S-x^lS
~~~

and the same theorem of Conlon and Lim applied on the left give, by (3),

~~~math
            s\ge \ln N\mathfrak d+
                      \sum_i\ln(1+e^{l u_i+v_i})-f(l).               \tag{4}
~~~

Here the three multipliers generate $K$ because $\alpha$ is included, and $\alpha$ is a unit. Also $I(1/y)=I(y)$ by inverting the affine map. Thus we may replace $\beta$ by its inverse, changing the signs of the $`v_i`$ and interchanging numerator and denominator ideals.

Average these bounds at $l=1$. With $`a_i=u_i/2`$ and $`b_i=v_i/2`$, use $`\cosh(a_i+b_i)\cosh(a_i-b_i)=\cosh^2 a_i+\sinh^2 b_i`$. Since $`|u_i|\le H<1/2`$, we have $`\cosh^{-2}a_i\ge1/2`$. Concavity of the logarithm gives

~~~math
 \begin{aligned}
   s&\ge \tfrac12 A+
         \tfrac12\sum_i\ln\left(1+\frac{\sinh^2 b_i}{\cosh^2 a_i}\right)
    \\ &\ge \tfrac12 A+\tfrac12\sum_i\ln\cosh b_i
       \ge \tfrac d2\ln\cosh h(\beta).
 \end{aligned} \tag{5}
~~~

The last line uses convexity and the Lipschitz constant one of $\ln\cosh$.

For multiplicatively independent $\alpha,\beta$, [Pontreau, Corollaire I.1](https://www.impan.pl/shop/en/publication/transaction/download/product/82160#page=3) gives $Hh(\beta)\ge 4\cdot10^{-42}(\ln(3d))^{-26}$ by taking the transposition and squaring. By (5) and $`H<1/2`$ this would require

~~~math
                      s\ge c\,d\,(\ln(3d))^{-52}                     \tag{6}
~~~

for an absolute $c>0$. The right side tends to infinity and has a strictly positive infimum over integers $d\ge1$. This proves dependence for any fixed $s$ in all sufficiently large degrees, and in every degree for sufficiently small $s$.

## Counting the slopes

For a dependent pair, $\beta=\zeta\alpha^a$ for a root of unity $\zeta\in K$ and an integer $a$. Indeed $\alpha$ is primitive modulo torsion. Otherwise taking a root modulo torsion in $K$ strictly decreases every score $f(1)+f(l)$ by evenness and strict increase of $\ln\cosh$ in absolute value, since $`f(l)=d\ln2+\sum_i\ln\cosh(lu_i/2)`$. Passing to a smaller field only removes repeated positive summands. This contradicts optimality of the Abel average. Primitivity gives the asserted form by Bézout in the torsion-free quotient, as in the [power restriction](the-multipliers-of-small-cost-at-a-four-dilate-minimum.md#multiplicative-dependence-and-the-scale).

Apply (4) to the choice between $\beta$ and $\beta^{-1}$ giving exponent $`|a|`$. It yields $`s\ge f(l+|a|)-f(l)`$ for every $l\ge1$. Letting $l$ tend to infinity gives

~~~math
                              |a|H\le s .                            \tag{7}
~~~

Equal exponents give a ratio of bounded order, so at most $`1+2\lfloor s/H_t\rfloor`$ listed slopes are possible whenever (6) is excluded. Conversely, the [simultaneous overlap examples](sharp-affine-overlaps-and-the-poisson-kernel-at-the-abel-minimum.md#a-test-using-a-single-intersection) give precisely this many slopes $x^a$ with distinct exponents in the indicated range. The order of every nontrivial ratio tends to infinity, and negative exponents work by inversion.

In bounded degree, (5) bounds the height of $\beta$ in terms of $s$. There are only finitely many possibilities uniformly in the field, by bounding the coefficients of the primitive minimal polynomial in terms of the degree and height. Distinct listed slopes require distinct lifts. Thus the number in the exceptional degrees from (6) is bounded by a constant depending only on $s$.

If $h=0$, every minimizing degree tends to infinity as $t\downarrow0$, so (1) follows for every fixed $s$. If $h>0$, (7) bounds the number outside the exceptional degrees by $1+2s/h$. This proves the equivalence. Finally (2) follows from [the unconditional estimate (2)](sharp-affine-overlaps-and-the-poisson-kernel-at-the-abel-minimum.md#a-test-using-a-single-intersection) for $`1-e^{-H_t}`$.
