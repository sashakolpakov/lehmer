# Prime-width block mergers in the original cyclic subset sums

Fix a prime $p$ and any $x\in\mathbb F_p^\times$. Let $Y_j$ count the subset sums of $1,x,\ldots,x^{j-1}$, and put $f_j=\log Y_j$. Compare three independent choices of block endpoints of length $\ell$ to their sum in consecutive blocks. Their sumset has size $Y_{3\ell}$, so their average multiplicity per resulting value is $Y_\ell^3/Y_{3\ell}$. Use the nonnegative quantity
~~~math
 b_\ell=\log\frac{3f_\ell}{f_{3\ell}}
       =-\log\left(1-\frac{\log(Y_\ell^3/Y_{3\ell})}{3\log Y_\ell}\right).
~~~
This statistic uses precisely the ordinary binary words in the given prime field.

Fix $k\ge1$ and a reduced residue class $a\bmod k$. For every $N\ge6$, uniformly over all primes and multipliers,
~~~math
 \sum_{\substack{3\ell\le N,\ \ell\ {\rm prime}\\ \ell\equiv a\bmod k}}
            \frac{\log\ell}{\ell}\, b_\ell
  = \frac{\log3}{\varphi(k)}\log\frac{N\log2}{\log Y_N}
       +O_k(1).                                                         \tag{1}
~~~
Consequently a uniform upper bound at $N=\lceil\log_2p\rceil$ on the left in **any one** fixed class is equivalent to uniform exponential growth at the marks under consideration. All the blocks in that sum fit inside the original word. In contrast, every nonprincipal Dirichlet-character twist has a uniformly convergent tail, with no condition on the order or size of $x$. For every $A>0$ and $L\ge3$,
~~~math
 \sup_{R\ge L}\left|\sum_{L<\ell\le R,\ \ell\ {\rm prime}}
          \chi(\ell)\frac{\log\ell}{\ell}\,b_\ell\right|
                   \ll_{k,A}(\log L)^{-A}.                             \tag{2}
~~~
Here $\chi$ is any nonprincipal character modulo $k$. Thus only the mean over prime widths can account for an unbounded loss.

## Uniformity in the word and the cutoff

One has $f_1=\log2$, $f_j\le f_{j+1}$ and $f_{i+j}\le f_i+f_j$ by splitting the word. For $t\ge1$ put
~~~math
 u(t)=\log\frac{\lfloor t\rfloor\log2}{f_{\lfloor t\rfloor}},\qquad
 b(t)=u(3t)-u(t).
~~~
At integers $b(m)=b_m$. On every $[T,2T]$ the total variation of $u$ is bounded by an absolute constant. Indeed $u$ is the difference, up to a constant, of two increasing functions, $\log\lfloor t\rfloor$ and $\log f_{\lfloor t\rfloor}$. Each increases by at most $\log3$ there, since $\lfloor 2T\rfloor\le3\lfloor T\rfloor$. Thus $b$ has uniformly bounded variation on each such interval and is also uniformly bounded, by applying the same argument from $t$ to $3t$.

On $[T,2T]$, the prime sum with measure $(\log\ell)/\ell$ in a fixed reduced class differs from $dt/(\varphi(k)t)$ by $O_{k,A}((\log T)^{-A-2})$ in cumulative mass on every subinterval. This follows by partial summation from the prime number theorem in fixed arithmetic progressions with the classical zero-free-region error. Against $b(t)$ the same estimate holds by bounded variation and partial summation, evaluated with the value at each atom of the prime measure. Equivalently the bound for all open, closed and half-open subintervals bounds integration against such a function. Sum this error over dyadic intervals to get a finite discrepancy constant depending on the mark and class, bounded uniformly in the mark. Its tail above $L$ is $O_{k,A}((\log L)^{-A})$. For a nonprincipal character the main measures cancel by character orthogonality, proving (2). [Prime number theorem in arithmetic progressions, Chapter 11](https://www.homepages.ucl.ac.uk/~ucahpet/IANTnotes2018.pdf#page=81)

For the principal term there is an exact cancellation in the integral:
~~~math
 \int_1^X b(t)\frac{dt}{t}
     =\int_X^{3X}u(t)\frac{dt}{t}-\int_1^3u(t)\frac{dt}{t}.
~~~
With $X=N/3$, the variation of $u$ on $[N/3,N]$ is absolutely bounded as above, including at the endpoints. This proves (1). Everything through (2) uses only the two word inequalities and $f_1=\log2$.

## One residue class per dyadic interval, chosen after seeing the sums

Fix $D>0$. On each $[2^j,2^{j+1})$ choose any integer $1\le k_j\le(1+j)^D$ and any reduced class $a_j\bmod k_j$. Both choices may depend on the multiplier, the cutoff and all the observed counts. Let $j(\ell)=\lfloor\log_2\ell\rfloor$. Then, simultaneously for every such choice,
~~~math
 \sum_{\substack{3\ell\le N,\ \ell\ {\rm prime}\\
        \ell\equiv a_{j(\ell)}\bmod k_{j(\ell)}}}
   \varphi(k_{j(\ell)})\frac{\log\ell}{\ell}b_\ell
      =(\log3)\log\frac{N\log2}{\log Y_N}+O_D(1).                     \tag{4}
~~~
In particular one may minimize the contribution separately on every interval. The modulus can be a power of two comparable to $(\log\ell)^D$, so the selected class may become increasingly sparse.

Indeed the Siegel–Walfisz theorem gives the preceding cumulative-measure estimate uniformly for $k_j\le(1+j)^D$, with error $O_{D,A}((1+j)^{-A})$ for every $A>0$. Multiplying by $\varphi(k_j)\le(1+j)^D$ preserves summability on choosing $A>D+2$. The bounded-variation proof on each interval and the integral identity now give (4). No common choice of the classes across primes or multipliers is needed. [Siegel–Walfisz theorem](https://www.rnta.eu/Nesin2017/PV-lecture1.pdf#page=19)

## The weight that can already be bounded

Now take $n=\lceil\log_2p\rceil$ and $\operatorname{ord}_p x\ge n$. For every fixed $\epsilon>0$ there is a constant independent of the mark such that
~~~math
 \sum_{3\ell\le n,\ \ell\ {\rm prime}}
     \frac{\log\ell}{\ell}
     \frac{b_\ell}{(\log\log(e^e+\ell))^{1+\epsilon}}\le C_\epsilon .
                                                                        \tag{3}
~~~
In particular the weight $(\log\ell)^\theta/\ell$ gives a uniform bound for each $\theta<1$. The bound in (1) with the full weight $\log\ell/\ell$ remains open for the unrestricted set of eligible marks.

For clarity, the arithmetic input for (3) is the simultaneous lower bound $f_j/j\gg(\log(2j))^{-3}$ for $1\le j\le n$. At full width, if $g=f_n/n$ is small the all-prime inverse supplies a nontorsion monic unit polynomial marking $x$ of degree $O(n)$ and log Mahler measure $H\ll g$. Voutier's degree bound gives $g\gg(\log(2n))^{-3}$. For $\sqrt n<j\le n$, splitting into blocks gives $f_n\le\lceil n/j\rceil f_j$ and $\log(2n)\ll\log(2j)$. [Full-width inverse, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Voutier's lower bound](https://arxiv.org/abs/1211.3110)

If $j\le\sqrt n$ and two different binary words coincide, trim their signed difference at both ends and select a monic irreducible unit factor $P$ vanishing at $x\bmod p$. Its degree is below $j$ and its log measure is at most $(\log j)/2$ by Jensen and Parseval. Every width-$j$ signed equality lifts to a root of $P$, because a nonzero resultant has log size $O(j\log(2j))<\log p$ for large $p$. Conversely every native equality reduces. If $P$ is nontorsion, the native binary atom bound and Voutier give $f_j/j\gg(\log(2j))^{-3}$. If $P$ is cyclotomic of conductor $r$, evaluation gives $x^r=1$, so $r\ge n$. Its degree is $\varphi(r)\ge\sqrt{r/2}\ge j/\sqrt2$, and the first $\min(j,\varphi(r))$ powers are linearly independent at its complex root. Here $\varphi(r)^2/r\ge1/2$ follows from the prime-power factors, each at least one except possibly that at two. If all the binary words are distinct the estimate is immediate. The finitely many small primes can be absorbed into the constants. [Native atom bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Apply (1) with $k=1$ at every prefix cutoff up to $n$. The cumulative full-weight prime sum through $T\le n/3$ is $O(1+\log\log(3T))$ uniformly. Partial summation, in the increasing variable $v=\log\log(e^e+T)$, bounds the integral with the additional weight $v^{-1-\epsilon}$ uniformly, giving (3). The earlier tripling integral applies to minima over integer polynomials. Equations (1)–(3) use only the cardinalities observed in one finite cycle at a time. [Tripling the Graeffe scores](integrability-of-the-tripling-error-of-the-unthresholded-graeffe-scores.md)
