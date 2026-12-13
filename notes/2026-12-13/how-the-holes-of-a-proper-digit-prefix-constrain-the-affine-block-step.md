# How the holes of a proper digit prefix constrain the affine block step

Take a prime $p$, a nonzero $x\in\mathbb F_p$, and integers $B,m\ge2$. Suppose all $B^m$ sums with digits $0,\ldots,B-1$ on the first $m$ powers of $x$ are distinct. Set $g=p-B^m$, $N=B^{m-1}$, $y=x^m$ and $n=\lceil\log_2p\rceil$. If

```math
                            N>g^2,
```

then $y=u/v\bmod p$ for coprime nonzero integers satisfying $|u|,|v|\le g$. This bound follows from the **two adjacent packings with the same middle**. It also holds with $g$ replaced by the observed numbers of runs of holes in two cyclic orders, as quantified below. For $g=1$ one must have $x^m=-1$. The bound on height is sharp whenever $x=B\bmod p$ and $N>g^2$, since then $y=-g\bmod p$ and the integer interval $[0,B^m)$ is proper.

For $y\ne-1$, the rational slope gives a transition matrix for the binary walk in successive length-$`m`$ blocks. On every length covered by the digit capacity, its singular-value moments are computed by an explicit one-dimensional carry matrix. In particular, at bounded $g$, every multiplier of order greater than $2m$ has an absolute positive binary support exponent, with a constant depending only on the bound for $g$. These statements require the stated proximity to covering the prime field. Exponential binary growth at unrestricted high-order marks remains open.

## The two middle boundaries

Let $A$ be the full $B$-digit prefix, $H=\mathbb F_p\setminus A$ and

```math
 M=\left\{\sum_{i=1}^{m-1}c_i x^i:0\le c_i\lt B\right\},\qquad S=B^{-1}M.
```

Properness exhibits both $A=M+[0,B-1]$ and $xA=M+y[0,B-1]$ as disjoint unions over $M$. In the cyclic order with step one, successive starts of the $N$ intervals in the first union have gaps at least $B$, with total excess $g$. A start $t$ has $t+B\notin M$ precisely when its gap is strictly larger than $B$. Thus

```math
     b_1=|S\setminus(S+1)|\le g,\qquad b_y=|S\setminus(S+y)|\le g .
```

The second inequality uses the order with step $y$ for the second union. More precisely $b_1$ equals the number of runs of $H$ in the ordinary cyclic order, and $b_y$ is the number of runs of $xH$ in the $y$-order, equivalently the number of runs of $H$ in the order with step $x^{m-1}$.

## A two-direction boundary inequality on the prime cycle

For any nonempty proper $S\subset\mathbb F_p$ and any $y\ne0$, define $b_1,b_y$ as above. Either

```math
                 \min(|S|,p-|S|)\le b_1 b_y,
```

or there are integers $(a,b)\ne(0,0)$ with $a+by=0\bmod p$, $|a|\le b_y$, $|b|\le b_1$.

For a proof, put $`\Lambda=\{(a,b)\in\mathbb Z^2:a+by=0\bmod p\}`$. Identify the $p$ unit cells of the square lattice modulo $\Lambda$ with the field. Mark the cells indexed by $S$. Orient each boundary edge of the marked region with its marked cell on the left. There are $b_y$ edges pointing right, $b_y$ pointing left, $b_1$ pointing up and $b_1$ pointing down. At every vertex this directed edge set has equal incoming and outgoing degree. Decompose it into directed cycles simple at their vertices, splitting any walk at repeated vertices.

Lift each cycle to the plane. A cycle of nonzero displacement already gives the claimed $(a,b)$, since its net coordinates use at most the indicated numbers of edges in either sign. Otherwise the cycles all lift to closed simple lattice polygons. If one polygon uses $r_i$ right edges and $u_i$ up edges, its interior contains at most $r_i u_i$ cells by its bounding rectangle. Fill those cells with the sign of the polygon's orientation and project the signed filling back to the quotient, adding multiplicities. Its boundary is the original cycle. The sum of the signed fillings and the indicator of $S$ therefore have the same oriented boundary. Their difference is an integer constant $c$ on the cells, since every pair of adjacent coefficients agrees. Hence

```math
  \min(|S|,p-|S|)\le \sum_{z\in\mathbb F_p}|1_S(z)-c|
             \le \sum_i r_i u_i\le b_y b_1.
```

In the digit application $N<p/2$. Thus $N>b_1 b_y$ gives a nonzero relation. Both coordinates are nonzero since the bounds are strictly below $p$. Dividing by their greatest common divisor yields $y=u/v$ with $|u|\le b_y$ and $|v|\le b_1$. In particular $N>g^2$ suffices. For the sharpness claim, any representation of $-g$ with both coordinates of absolute value strictly less than $g$ would give an ordinary integer equality $u=-gv$, since $|u+gv|<g+g^2<p$. This is impossible for nonzero $v$.

The possibility $x^m=1$ is already excluded by properness. If $x=1$ the first two digits can be interchanged. Otherwise $1+x+\cdots+x^{m-1}=0$ gives two distinct binary words with the same endpoint. This proves the asserted classification at $g=1$.

## Actual binary vertices and moments of the affine step

Suppose $y=u/v$ as above and $y\ne\pm1$. Set $W=|u|+|v|$ and $h=\max(|u|,|v|)\ge2$. Let $L,r\ge1$ be integers with $rW^{L-1}<B$. Use the uniform binary affine block operator

```math
  (Tf)(z)=2^{-m}\sum_{\epsilon\in\{0,1\}^m}
          f\left(yz+\sum_{i=0}^{m-1}\epsilon_i x^i\right).
```

Put $J=\lfloor r/\big||u|-|v|\big|\rfloor$. With rows and columns indexed by integers in $[-J,J]$, define

```math
     C_r(s,t)=4^{-r}\binom{2r}{r+v s-u t},
```

taking the binomial coefficient as zero outside its usual range. Then

```math
    \frac1p\mathrm{Tr}\!\left(\big[(T^L)^*T^L\big]^r\right)
                       =\left((C_r^L)_{00}\right)^m .                 \tag{1}
```

Indeed, in the additive character basis $T^L$ is a permutation times a diagonal matrix whose entries are the Fourier transform of the fair binary sum on the first $mL$ sites. Thus the left side is the collision probability of two independent sums of $r$ complete binary words on those sites. Multiply the endpoint by $v^{L-1}$ and split the positions according to their residue $i\bmod m$. Each lane then has integer digit

```math
                 \sum_{j=0}^{L-1} k_j u^j v^{L-1-j},\qquad 0\le k_j\le r .
```

The possible digits lie in an integer interval of diameter at most $r\sum_j|u|^j|v|^{L-1-j}\le rW^{L-1}<B$. Translating these intervals into the proper box proves that two full endpoints coincide precisely when the two integer digits in every lane agree. Inside one lane let $d_j$ be the difference of two independent binomial digits with parameters $(r,1/2)$. The differences are independent with $\Pr(d_j=a)=4^{-r}\binom{2r}{r+a}$. The lane agrees exactly when $\sum d_j T^j$ is divisible in $\mathbb Z[T]$ by the primitive polynomial $vT-u$, by Gauss's lemma. Writing the quotient coefficients as carries $c_j$, this means $d_j=vc_{j-1}-uc_j$ with $c_{-1}=c_{L-1}=0$. If $|u|>|v|$, forward substitution gives $|c_j|\le J$ using $|d_j|\le r$. If $|v|>|u|$, backward substitution gives the same bound. The carry sequence for a given input is unique. Summing its path probabilities gives $(C_r^L)_{00}$ per lane and proves (1).

When $r<h$, a nonzero polynomial with nonzero end coefficients of magnitude at most $r$ cannot have root $u/v$, since $u$ must divide its lowest nonzero coefficient and $v$ its highest. Thus every lane collision is digitwise equality, and (1) reduces to

```math
       \frac1p\mathrm{Tr}\!\left(\big[(T^L)^*T^L\big]^r\right)
          =\left[4^{-r}\binom{2r}{r}\right]^{mL}.
```

At $r=1$, every one of the $2^{mL}$ binary vertices has a distinct endpoint. For the original width take

```math
 L=\min\left(\left\lfloor n/m\right\rfloor,              1+\left\lfloor\ln(B-1)/\ln W\right\rfloor\right).
```

This gives $\ln Y_n(x)\ge mL\ln2\gg \ln p/\ln(2g)$ when $N>g^2$ and $y\ne-1$. In fact the existing moving-rational-return estimate also bounds the negative log largest atom of the fair binary sum below by a constant times $n\ln(2+\ln(2g))/\ln(2g)$. It applies to the actual return just obtained, with exponent $m\le n$ and $W\le2g$. [Every-prime estimate for a rational power return](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md)

## Allowing holes and repeated digit vectors

The boundary argument also applies when the box map has collisions. Keep the same sets $A,M,S$, put $N=|M|$, and count separately the holes $g=p-|A|$ and excess digit vectors $e=B^m-|A|$. In either cyclic order let $l_i$ be the positive gaps between successive starts in $M$. Each start covers its own position and the next $B-1$ sites. The covered length between consecutive starts is exactly $\min(l_i,B)$, since the latest start covers at least as far as any earlier start. It follows that

```math
   \sum_i(l_i-B)_+=g,\qquad \sum_i(B-l_i)_+=BN-|A|\le e .
```

Each gap differing from $B$ costs at least one in these sums. Thus $b_1,b_y\le g+e$. If $\min(N,p-N)>(g+e)^2$, the same winding argument gives $y=u/v$ with $|u|,|v|\le g+e$. The sharper condition $\min(N,p-N)>b_1b_y$ remains available using the actual two directional boundaries.

For $y\ne\pm1$ and $rW^{L-1}<B$, let $Q$ be the normalized trace on the left of (1). The bounded integer lane vectors still fit inside a translate of the original digit cube. Every fiber of its evaluation map has size at most $1+e$, since the total excess over all fibers equals $e$. Cauchy–Schwarz on each fiber now bounds the modular collision probability by

```math
       ((C_r^L)_{00})^m\le Q\le (1+e)((C_r^L)_{00})^m.
```

At $r=1$ the $2^{mL}$ binary words still give distinct native integer lane vectors. At most $e$ of these distinctions can be lost in the projection, so the modular support is at least $2^{mL}-e$. For any fixed bound on $g+e$, this again gives a positive exponential support bound whenever the order exceeds $2m$, $N$ tends to infinity, and $mL\le n$ with the maximal $L$ above.
