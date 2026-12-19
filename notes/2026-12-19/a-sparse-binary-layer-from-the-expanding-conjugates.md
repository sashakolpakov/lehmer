# A sparse binary layer from the expanding conjugates

A single thin layer of binary words can carry the full log Mahler measure term. For example, if $H\to0$ is the log measure of a Salem unit, one site per block of length

~~~math
                  (1+o(1))\,\frac{\ln(1/H)}{H}
~~~

suffices to get log support at least $(1-o(1))nH$ at width $n$ with many complete blocks. The number of ones is asymptotically the smallest possible by counting subsets.

The general result below works with a growing number of expanding conjugates, with no separation hypothesis on their radii or angles apart from a condition on exact coincidences after powering. It uses one selected position in each of several independently variable windows per block.

## The finite construction

Let $\alpha$ be a nontorsion algebraic unit and select $r\ge1$ distinct conjugates $z_i$ outside the unit circle, in a list closed under complex conjugation. Put

~~~math
     h=\max_i\ln|z_i|,\qquad H_*=\sum_{i=1}^r\ln|z_i|.
~~~

Here $`H_*`$ can be smaller than the log Mahler measure $H$ of $\alpha$. Use a positive integer $t$ and a real number $L>0$ satisfying

~~~math
 \begin{gathered}
       u=t h\le2 e^{-L},\qquad
       \beta_i=z_i^{-t}\ \text{pairwise distinct},\qquad
                     \max_i |1-\beta_i|\le 10 e^{-L}.
 \end{gathered}                                                       \tag{1}
~~~

**Theorem 1.** There is an absolute $C$ such that whenever $L\ge 2C\omega$, with $\omega=r\ln(2+L/r)$, put

~~~math
        B=\left\lfloor\frac{L-C\omega}{u}\right\rfloor,
                        \qquad q=tB .                                 \tag{2}
~~~

Inside $[0,q)$ there are $r$ disjoint arithmetic progressions of step $t$, each with at least $\exp(L-O(r))$ sites. In every one of $k$ consecutive blocks of length $q$, use the translates of these same progressions. Choose one site from each progression in each block, with no other sites used. For **every** $k\ge1$, the number $Y$ of distinct sums of the corresponding powers of $\alpha$ satisfies

~~~math
                    \boxed{\ln Y\ge k q H_* .}                        \tag{3}
~~~

The same bound holds for any initial shift of the blocks. Thus at width $n$ the layer with exactly $r\lfloor n/q\rfloor$ ones has log support at least $`(n-q)H_*`$.

When no two selected roots have quotient a root of unity, (1) is available with

~~~math
              L=\frac{\ln(1/h)}{a+1},\qquad
      a=\#\{\text{nonreal conjugate pairs in the list}\}              \tag{4}
~~~

for small $h$. Indeed set $K=\lfloor e^L\rfloor$. By placing $K^a+1$ successive multiples of the vector of doubled angles in turns into $K^a$ equal boxes, obtain $1\le s\le K^a$ with all coordinates of the $s$-th multiple within $1/K$ of an integer. Take $t=2s$ to handle the real roots as well. Then $th\le2e^{-L}$, and $|1-z_i^{-t}|\le th+2\pi/K\le10 e^{-L}$ for large $L$. For a real list use $s=1$.

In particular if $r=o(L)$, then $\omega=o(L)$ and the fraction of ones per complete block is

~~~math
            \frac rq=(1+o(1))\frac{rh}{L}
                      =(1+o(1))\frac{r(a+1)h}{\ln(1/h)}              \tag{5}
~~~

using (4). The largest radius sets the block size for this list. For disparate radii one may use **any** conjugation-closed sublist, recomputing $r,a,h$ and retaining the exact sum of its log radii in (3). This permits trading a small omitted mass for fewer windows. The bound for retaining every root still uses the largest log radius.

## A basis that permits independent moves

Use the real $r$-dimensional space of tuples with real entries at real roots and conjugate entries at paired roots. Let $A$ be the diagonal map with entries $\beta_i$ in these coordinates, and $v_j=A^j\mathbf 1$ for all integer $j$. Put $M=\lfloor1/u\rfloor$. Choose integers $m_1,\ldots,m_r$ in $[0,rM)$ maximizing the absolute determinant of the columns $v_{m_i}$ in fixed real coordinates. The maximum is positive by Vandermonde and (1). Work in this basis from now on with the maximum norm and its induced matrix norm. Then

~~~math
                 v_{m_i}=e_i,\qquad \|v_j\|\le1
                                     \quad(0\le j\lt rM)
~~~

by replacing one column. We will prove with absolute constants that

~~~math
             \|A-I\|\le\exp(O(r)-L),\qquad
             \|A^{-B}\|\le\exp(Bu+O(\omega)).                        \tag{6}
~~~

The use of the same basis for both bounds avoids any loss depending on the smallest spacing between the $\beta_i$.

### Bounds for orbit segments

For a vector sequence $w_j$ satisfying a monic recurrence of order $r$ with all characteristic roots of modulus at most one, and $`\|w_j\|\le1`$ for $0\le j<r$, we have

~~~math
              \|w_j\|\le r\,2^r\binom{j+r-1}{r-1}\quad(j\ge0).
~~~

Indeed multiply its generating series by the product of $1-\lambda X$ over the characteristic roots with multiplicity. The resulting polynomial has degree below $r$ and coefficient norms at most $2^r$. Expand the reciprocal product geometrically.

Every residue class of $j$ modulo $M$ has its first $r$ nonnegative indices in $[0,rM)$. Apply the recurrence estimate there with roots $\beta_i^M$. This bounds $`\|v_j\|`$ for $0\le j\le 2rM$ by $\exp(O(r))$. Thus $`\|A^l\|\le\exp(O(r))`$ for $0\le l\le rM$, by considering the $r$ columns $v_{m_i+l}$.

In reverse, start at the largest index $j_0<rM$ in a given residue class. Use the sequence $e^{-k M u}v_{j_0-kM}$ with roots $e^{-Mu}\beta_i^{-M}$ of modulus at most one. Its initial $r$ norms are at most one. For the column $A^{-B}e_i=v_{m_i-B}$ choose the class of $m_i-B$. Then $k=(j_0-m_i+B)/M$ is nonnegative, $k\le r+2L$, and $kMu\le Bu+r$, using $Mu\ge1/2$ and (2). The recurrence estimate and $\ln\binom{k+r}{r}\le r\ln(\mathrm e(1+k/r))$ give the second bound of (6), absorbing the factor $r$ from columns to matrix norm.

### The small step

Take $\ell=\lfloor e^L/100\rfloor$. The eigenvalues of $W=A^\ell-I$ have modulus at most $1/8$ by (1) and $|\beta_i|<1$. For $0\le j<r$ we have $`\|W^j\|\le2^j \exp(O(r))`$ by the preceding forward bound since $\ell\le M$. Apply the recurrence estimate to the matrix sequence $(8W)^j$, scaling the initial bound to one. Since $\binom{j+r-1}{r-1}\le2^{j+r}$, this gives

~~~math
                       \|W^j\|\le\exp(O(r))\,4^{-j}.
~~~

The binomial series for $(I+W)^{1/\ell}$ therefore converges absolutely. It gives $A$ since every $\beta_i$ is close enough to one that $|\ell\arg\beta_i|<\pi$ by (1), and $A$ is diagonalizable. Every coefficient after the constant term has magnitude at most $1/\ell$. This proves the first bound of (6).

## Covering by the binary choices

Take a sufficiently large absolute $C_1$ and set $w=\lfloor\exp(L-C_1r)\rfloor$. By increasing $C$ in (2) after fixing $C_1$, we can ensure $w\ge4$, $rM+2w<B$ and, by (6),

~~~math
          \max_{0\le j\le 2w}\|A^j-I\|\le1/(4r),
                       \qquad \|A^{-B}\|\le w/2 .                    \tag{7}
~~~

For the first bound use $`\|A^j-I\|\le\exp(j\|A-I\|)-1`$. For the second use $Bu\le L-C\omega$ and $\omega\ge r\ln2$. All implicit constants in (6) are independent of $C$ for $L\ge2C\omega$ and $C$ sufficiently large.

Use the windows $m_i+[0,2w]$ in stride coordinates. They are disjoint. Otherwise $m_l=m_i+j$ for two different centers and $0\le j\le2w$, after exchanging them if necessary. This gives $A^j e_i=e_l$, violating (7). Thus every independent choice uses exactly $r$ positions, with no repetitions.

For an integer vector $x$ with $`\|x\|\le w`$, place one mark at $m_i+w+x_i$ in each window. From the resulting sum of vectors subtract the sum at $x=0$, then apply the invertible map $(A-I)^{-1}$. This gives

~~~math
    F(x)=\sum_{i=1}^r
        \left(\sum_{j=0}^{w+x_i-1} A^j e_i-\sum_{j=0}^{w-1} A^j e_i\right).
~~~

The linear map used here commutes with $A$. Interpolate each summand linearly on the real intervals between adjacent integer choices of $x_i$. By (7), $F(x)=x+g(x)$ where $g(0)=0$ and $g$ has Lipschitz constant at most $1/4$ in the maximum norm. Indeed on each interval the error slope of the $i$-th summand is $A^j e_i-e_i$ of norm at most $1/(4r)$.

Let $\mathcal B$ be the closed cube of radius $w/2$ in this norm. For any $y\in\mathcal B$, the map $x\mapsto y-g(x)$ contracts the closed cube of radius $w$ into itself. At its fixed point $F(x)=y$. Rounding every coordinate to the nearest integer gives a legal choice $x'$ with $`\|F(x')-y\|\le 5/8`$. Thus (7) gives

~~~math
       \mathcal B\subseteq\bigcup_{\substack{x'\in\mathbb Z^r
                                   \\ \|x'\|\le w}}
                                 \big(F(x')+A^B\mathcal B\big).
~~~

After $k$ iterations every translate has volume $`|\det A|^{kB}\mathop{\mathrm{vol}}\mathcal B=e^{-kqH_*}\mathop{\mathrm{vol}}\mathcal B`$. Hence at least $`e^{kqH_*}`$ distinct translation vectors occur.

Undo the common linear map and the fixed translations from the baseline choices. The vectors now have coordinates given by sums of $z_i^{-l}$ with $l$ in the $k$ successive blocks of length $q$, on the stated windows multiplied by $t$. Reverse the $kq$ sites by multiplying each coordinate by $z_i^{kq-1}$. This gives the same reflected windows in each block in ordinary positive powers. Equality at $\alpha$ would imply equality at every selected conjugate. Distinct vectors thus give distinct native readings, proving (3).

## Consequences at vanishing rate

Suppose $H\to0$ with no torsion quotient among distinct expanding conjugates. Use the full expanding list. If $r=o(\sqrt{\ln(1/H)})$, then (4) gives $r=o(L)$ and (5) gives $r/q=o(H)$. Provided $q=o(n)$, a layer of weight $o(nH)$ already has log support at least $(1-o(1))nH$. For bounded $r$ the weight is $O_r(nH/\ln(1/H))$. This order is necessary for **any** subset of binary words of at most that weight if it has this log support. In detail, with $k/n\to0$ the log number of words of weight at most $k$ is at most $k\ln(\mathrm e n/k)$ by the binomial bound, so

~~~math
          \ln Y\ge(1-o(1))nH
             \quad\Longrightarrow\quad
                   k\ge(1-o(1))\frac{nH}{\ln(1/H)} .                 \tag{8}
~~~

For $r=1$ we have $a=0$, $h=H$, and the construction attains (8) to relative error $o(1)$. The statement applies in particular to Salem units.

There is a direct consequence for the [selected prime multipliers](a-binary-count-at-the-first-doubling-of-the-relation-length.md#finite-test). Suppose the selected score rates $f_j$ tend to zero. At each minimizing lift of width $n=2^j$, all powers preserve degree eventually by the [class product argument](disjoint-powers-and-a-joint-count-at-all-the-retained-widths.md#every-power-preserves-degree), and $H\gg j^{-3}$ by the [degree bound](the-ratio-count-at-a-decrease-of-the-selection-score.md#proof). Along any subsequence with the stated restriction on $r$, we have $h\ge H/r$ and $q\le \ln(1/h)/h=o(n)$. The entire selected binary partition agrees with the native one, so (3)–(8) hold for the actual sums in the prime cycle.

If also $u_j=t_jd_j/(n f_j)\to0$ on this subsequence, the [two score bounds (5)](a-binary-count-at-the-first-doubling-of-the-relation-length.md#charging-all-later-visits-to-the-first-doubling) show that the full binary log support is $(1+o(1))nH$. The indicated sparse layer then retains a $1-o(1)$ fraction of the full log support. In particular, failure of **every** layer with $o(nH)$ ones to retain that fraction along any such subsequence rules out $r=o(\sqrt{\ln(1/H)})$ there.

More generally the prime-field conclusion (3) holds at any root of $P$, the minimal polynomial of $\alpha$, modulo a prime $p$ with

~~~math
             \ln p>d\ln(2kr)+kqH,\qquad d=\deg P .
~~~

A nonzero difference of two such native readings has log absolute norm at most the right hand side by the coefficient one-norm and the word length. A spurious zero after reduction would force this norm to be divisible by $p$.

This gives a restriction on thin layers of actual small-rate words. It leaves open a positive lower bound on the rate per original site.
