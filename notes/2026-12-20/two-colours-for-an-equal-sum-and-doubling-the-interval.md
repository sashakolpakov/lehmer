# Two colours for an equal sum and doubling the interval

## An equivalent question without a crossing

Let $p$ be an $n$-bit prime and let $x$ have order at least $n$ modulo $p$. Take $m=\lfloor n/2\rfloor$. For $h\ge 1$ let $A(m,h)$ count ordered pairs of lists of $h$ indices from $[0,m)$ with

~~~math
              x^{i_1}+\cdots+x^{i_h}
                 =x^{j_1}+\cdots+x^{j_h}\pmod p .
~~~

Repetitions are allowed and $A(m,0)=1$. Choose a pair uniformly from this count. Colour each of its $2h$ slots red or blue. A colouring is valid if the red lists have equal lengths and equal sums. The same then holds for blue. Let $T$ count the valid colourings, including the two constant ones. Let $`T_*`$ count the colourings requiring only equality of the red sums. Let $L$ count the distinct indices occurring on both sides.

**Theorem.** The following assertions are equivalent. Each positive constant is absolute and may be different. All bounds are required for all sufficiently large eligible inputs.

1. The ordinary subset sums of $1,x,\ldots,x^{n-1}$ have cardinality at least $e^{cn}$.
2. For every $1\le h\le m$, the mean number of shared indices satisfies $\mathbb E L\ge c h$.
3. For every $1\le h\le m$, the mean number of valid colourings satisfies $\mathbb E T\ge e^{ch}$.
4. For every $1\le h\le m$, the mean with unrestricted red lengths satisfies $`\mathbb E T_*\ge e^{ch}`$.
5. For every $1\le h\le m$, doubling the interval gives $A(2m,h)\ge e^{ch} A(m,h)$.

In assertions 3 to 5 one can also allow every integer $h\ge1$. The following bounds are unconditional for all $h\ge1$.

~~~math
   \boxed{\displaystyle
   \frac{A(2m,h)}{A(m,h)}
      \ \ge\ \mathbb E T_*\ \ge\ \mathbb E T
      \ \ge\ \prod_{j=0}^{h-1}\left(1+\frac{h}{m+j}\right)
      \ \ge\ \left(1+\frac h{m+h}\right)^h .}                        \tag{1}
~~~

The comparison with the doubled interval holds for two consecutive blocks in which the second list of group elements is the image of the first under an additive automorphism. The lower bounds on the means need only a single arbitrary list in a finite abelian group.

In particular any sequence with $\ln\mathbb E T=o(h)$ has $h/m\to0$. On a sequence forced by failure of assertion 1 there is a specified $h\to\infty$ for which even $`\mathbb E T_*=e^{o(h)}`$. For any fixed $\eta>0$ the proportion of pairs with $L\ge\eta h$ is then at most $\exp(-(\eta\ln2)h+o(h))$. Thus even a subexponentially small fraction of pairs with linearly many shared indices would suffice uniformly in the sparse range.

## Counting the colourings

Write $A_i=A(m,i)$. Choosing which slots are red and filling the two colours separately gives

~~~math
       \mathbb E T=\sum_{i=0}^h\binom hi^2\frac{A_i A_{h-i}}{A_h}.
                                                                         \tag{2}
~~~

Translate all red indices by $m$. This multiplies both red sums by $x^m$ and the output records the colouring by the halves containing its indices. This injection works even for $`T_*`$ and gives the first inequality in (1).

For each common index designate its first occurrence on each side. Colour any selection of these designated pairs red and all other slots blue. Thus $T\ge2^L$ pointwise, so assertion 2 implies 3 by Jensen. Assertions 4 and 5 follow by (1).

Let $F=\sum_{j<m}\chi(x^j)$ with $\chi$ a uniform additive character. Then $A_i=\mathbb E|F|^{2i}$, so the ratios $B_i=A_i/A_{i-1}$ increase weakly and are at most $m^2$. Also a single list of length $i$ has at most $\binom{m+i-1}i$ multiplicity vectors. Cauchy–Schwarz gives

~~~math
              A_i\ge \frac{m^{2i}}{\binom{m+i-1}i}.
~~~

Use $A_{h-i}/A_h\ge B_h^{-i}$ in (2), and write $(m)^{\overline i}=m(m+1)\cdots(m+i-1)$. We obtain

~~~math
 \mathbb E T
   \ge\sum_{i=0}^h\binom hi
      \frac{h(h-1)\cdots(h-i+1)}{(m)^{\overline i}}
         \left(\frac{m^2}{B_h}\right)^i.                              \tag{3}
~~~

Replacing $m^2/B_h$ by one, the sum is
$\binom{m+2h-1}h/\binom{m+h-1}h$ by Vandermonde's identity. Indeed after multiplication by the denominator the summands are $\binom hi\binom{m+h-1}{h-i}$. This gives (1). Retaining the ratio instead gives

~~~math
              \mathbb E T\ge\left(1+
                        \frac{h m^2}{e(m+h)B_h}\right)^h,             \tag{4}
~~~

since the geometric mean of the first $i$ falling factors of $h$ is at least $(h!)^{1/h}\ge h/e$. The last bound in (1) handles all $h\ge m$ with base at least $3/2$.

## How many distinct indices coincide

For $1\le h\le m$ we have the two-sided comparison

~~~math
                \boxed{\displaystyle
                 \mathbb E L\asymp \frac{h^2 m}{B_h}.}                 \tag{5}
~~~

The constants are absolute. Indeed write $a_v,b_v$ for the multiplicities of index $v$ on the two sides, $N=\sum_v a_v b_v$. Marking one slot on each side at the same index gives $\mathbb E N=h^2 m/B_h$. Pointwise $L\le N$ and
$N^2\le L\sum_v(a_v b_v)^2$. For $h\ge2$ expand the square with one or two distinct marked slots on each side. The absolute Fourier integrals for three and four marked slots are bounded respectively by $\sqrt{A_{h-1}A_{h-2}}$ and $A_{h-2}$, since all marked slots at a fixed index contribute characters of modulus one. Thus

~~~math
          \mathbb E\sum_v(a_v b_v)^2
              \le\mathbb E N\left(1+\frac{h-1}{\sqrt{B_{h-1}}}\right)^2 .
~~~

The multiplicity bound gives $B_i\ge A_i^{1/i}\ge mi/(2e)$ for $1\le i\le m$. Hence the last square is bounded by an absolute constant. Apply Cauchy–Schwarz to $\mathbb E N$ to prove (5), with $h=1$ immediate.

Suppose assertion 1 holds. The first $m$ positions have at least $\exp(c'n)$ ordinary sums, since the original interval consists of two translates and at most one extra site. The [dissociated set and translate argument](a-sharp-transition-for-the-largest-fourier-coefficient-on-the-prime-cycle.md#the-upper-estimate-under-uniform-growth) on these $m$ positions gives $\ln\mathbb E\exp(t\Re F)\le Cmt^2$ for all real $t$. The same proof applies to $\Im F$ and both signs by rotating the characters in the linear factors, since no nonempty signed relation survives the average on a dissociated set. The constant depends only on the growth constant.

Exponential Markov bounds give $\Pr(|F|>v)\le4\exp(-v^2/(8Cm))$, and integration gives $A_{2h}\le(C' m h)^{2h}$. By log convexity and the lower estimate above,

~~~math
             B_h\le(A_{2h}/A_h)^{1/h}\ll m h .
~~~

Equation (5) now proves assertion 2. In particular linear growth in (5) asks for a uniform bound on just one consecutive ratio, $B_h/(mh)$.

## A sequence with almost no gain from doubling

Suppose assertion 1 fails. Write $S$ for the log number of ordinary sums on the full interval. Use the [sequence at the factorial crossing](a-single-endpoint-count-at-the-factorial-crossing.md#why-this-particular-crossing) and take

~~~math
             h=\min\{i\ge1:(2i)^{2i}A(m,i)\ge (2i)!\,m^{2i}\}.
~~~

This choice uses only the shorter interval. On this sequence $S\to\infty$, $S=o(n)$ and the log measure $H$ of the lifting unit satisfies $nH\sim S$. At both widths $w=m,2m$, the [walk estimates (3) and (6)](halving-a-cayley-return-by-exchanging-two-prefixes.md#the-first-crossing-at-all-lengths) give, for $2i/(wH)\to v>0$,

~~~math
     \frac1{wH}\ln\frac{A(w,i)}{w^{2i}}\ \longrightarrow
       \ v\ln u-u,\qquad u=\min(v,1).                                  \tag{6}
~~~

Indeed the degree error is $o(S)$ and the same norm comparison applies on both intervals. At width $m$ the crossing proof now gives $2h/(mH)\to1$. For $v<1$ the limit is below $-v$ and log convexity excludes every earlier crossing. For $v>1$ the limit is above $-v$ and Stirling's formula guarantees a crossing by then.

Thus $h\sim S/4$. At width $m$ the limit in (6) uses $v=1$ and at width $2m$ it uses $v=1/2$. The normalizing powers give an exact cancellation at leading order,

~~~math
    \ln\frac{A(2m,h)}{A(m,h)}
         =2h\ln2+2mH\left(-\frac{\ln2}2-\frac12\right)+mH+o(h)
         =o(h).
~~~

This contradicts assertion 5 and completes the equivalence. It also shows that testing assertion 5 only at this one $h$ suffices, using the all-length version. Markov's inequality for $`2^L\le T_*`$ proves the announced exceptional fraction.

## A random subsum after the full sum is revealed

The unrestricted colouring count has a further consequence. Write $Y$ for the common sum of the returning lists. Given $Y=y$, the two lists are independent uniform lists having sum $y$. Let $\mu_y$ be the law of a random subsum of one such list, selecting each slot independently with probability $1/2$. Then

~~~math
        \mathbb E_Y\sum_z\mu_Y(z)^2
            =4^{-h}\mathbb E T_*
            \le 4^{-h}\frac{A(2m,h)}{A(m,h)} .                         \tag{7}
~~~

Indeed conditional coincidence of the two red sums is exactly the collision probability on the left. In the sequence above, for each fixed $\epsilon>0$ the conditional support has at least $\exp((\ln4-\epsilon)h)$ points except on a set of $Y$ of probability at most $e^{-\epsilon h+o(h)}$, by Cauchy–Schwarz and Markov. A single specified list has at most $2^h$ subsums. The larger support in (7) allows the list to vary subject to its revealed sum.

The remaining problem is to obtain any fixed exponential base greater than one for the average number of colourings when $h\to\infty$ and $h/m\to0$. The product in (1) gives only a logarithmic gain of order $h^2/m$ in this range.
