# Expansion of consecutive trajectories by a dilation and a shift

## A lower bound for the selected finite sets

Use the [experiment with all shifts in one digit set](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#a-finite-count-in-one-prime-cycle) at a sufficiently large width $n$. In particular the prime has bit length $n^2$, $G$ is the selected fitting minimizer, $D=\deg G$, and $P$ projects off the span of its fitting shifts. Write

~~~math
       A=W_n(n),\qquad S=\ln|A|,\qquad X_r A=\bigcup_{j=0}^r x^j A .
~~~

Use $B(X_r A)$ for the sum of $B$ copies, with separate choices of shift. Choose **any** irreducible factor of $G$ vanishing at $x$ modulo the selected prime. Denote one complex root by $\theta$, its degree by $d$, and its conjugates by $\theta_i$. Put

~~~math
 H=\ln M(\theta),\qquad
 U=\frac d2\ln\left(2\cdot40000^2\, nD/d\right),\qquad
 H_{c,r}=\sum_{i=1}^d(\ln c+r\ln|\theta_i|)_+ .
~~~

Here $(w)_+=\max(w,0)$. All these quantities use the actual input and minimizing polynomial.

**Theorem.** For $1\le r\le n$, $1\le c\le e^n$ integral and $B\ge c+1$,

~~~math
 \boxed{\displaystyle
    \ln |B(X_r A)|\ \ge\ \ln |A+c x^r A|
       \ \ge\ S+\frac{S}{1+\lfloor U/H_{c,r}\rfloor}
       \ \ge\ S+\frac{S H_{c,r}}{U+H_{c,r}} .}                       \tag{1}
~~~

In the middle expression $c x^r A$ is the dilation of each element by the scalar $c x^r$. In particular $H_{1,r}=rH$ and $H_{c,r}\ge\max(rH,d\ln c)$. The same estimate applies at $r=0$ for $c\ge2$. The bound uses even the intermediate visits to the digit set, through a matrix for multiplication by a difference.

## Lifting exactly the sums being tested

The [rank test and its equality case](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#two-counting-estimates) give $G(x)=0$ and $H\le \ln M(G)\le t_n<0.17$. The root $\theta$ is a nontorsion algebraic unit. Indeed any cyclotomic factor vanishing at $x$ would have index equal to the order of $x$, since its degree below $n$ excludes indices divisible by $p$. But $\varphi(j)\ge j/(1+\log_2 j)>n$ for $j\ge n^2$ and large $n$.

For any integer polynomial $f$ of degree less than $2n$ and coefficient one-norm at most $126 n(1+e^n)$, we have

~~~math
                     f(x)=0\pmod p\quad\Longleftrightarrow\quad
                     f(\theta)=0 .                                   \tag{2}
~~~

One detail in the norm bound is that $d=o(n)$ uniformly over the selected inputs. Indeed $d\le D=o(n)$ by the [degree bound at the selected width](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#a-chain-of-differences-gives-the-lower-bound). If $f(\theta)\ne0$, its absolute norm is at most
$`\|f\|_1^d\exp(2nH)=\exp(o(n^2))<p`$. The norm is divisible by $p$ if $f(x)=0$, by the homomorphism $\mathbb Z[\theta]\to\mathbb F_p$. This proves (2).

Represent each $a\in A$ by one of its words in the defining digit set $T_n$. Evaluation at $\theta$ gives a well-defined lift $\widetilde a$ independent of the choice by (2). The lifted set $\widetilde A$ is symmetric and has the same size. The same argument at every time gives the following simultaneous property. For each $z\in\widetilde A-\widetilde A$ and each $0\le j<n$, there is an integer word $w_j$ of length $n$ with

~~~math
           w_j(\theta)=\theta^j z,\qquad
                        \|P w_j\|\le40000\sqrt D .                    \tag{3}
~~~

Indeed subtract the appropriate orbit representatives at time $j$ and use (2) on the difference from the shifted representatives at time zero. Finally (2) gives

~~~math
           |A+c x^r A|=|\widetilde A+c\theta^r\widetilde A| .
~~~

There is no extension of (2) to unbounded word lengths in this argument. All subsequent iterations take place in the number field.

## A bound on the multiplication matrix

Let $\pi$ project off the real space of fitting multiples of the minimal polynomial of $\theta$ at width $n$, and put $E=\pi\mathbb R^n$. Then $\dim E=d$ and $\pi P=\pi$. Evaluation identifies $E$ with $\mathbb Q(\theta)\otimes_{\mathbb Q}\mathbb R$ as a real vector space, using the real extension of the power basis map. Let $L_z$ on $E$ represent multiplication by $z$. By (3), for each coordinate vector $e_j$,

~~~math
                     L_z\pi e_j=\pi w_j .
~~~

Since $\sum_j(\pi e_j)(\pi e_j)^{\mathsf T}$ is the identity on $E$, and the complex eigenvalues of $L_z$ are the conjugate evaluations $z_i$ counted over all $d$ embeddings,

~~~math
             \sum_i |z_i|^2
            \le \mathop{\mathrm{tr}}(L_z^* L_z)
            =\sum_{j=0}^{n-1}\|\pi w_j\|^2
            \le40000^2 nD .                                          \tag{4}
~~~

The inequality follows by unitary triangularization and needs no bound for a change of eigenbasis. In particular when $D=d$ this replaces an individual bound of order $n$ at every conjugate by a root mean square bound of order $\sqrt n$.

Put $\gamma=c\theta^r$. If $z=\gamma^m w\ne0$ with both $z,w$ in the difference set, then $|N(z)|\ge c^{md}$ by integrality of $w$ and the unit norm of $\theta$. On the other hand (4) and the arithmetic-geometric mean inequality give

~~~math
     |N(z)|\prod_i\max(1,|\gamma_i|^{-m})
         =\prod_i\max(|z_i|,|w_i|)
         \le\left(\frac{2\cdot40000^2 nD}{d}\right)^{d/2}.
~~~

Consequently $mH_{c,r}\le U$, since $\sum_i\ln|\gamma_i|=d\ln c$. For $m=1+\lfloor U/H_{c,r}\rfloor$ every sum in $\widetilde A+\gamma^m\widetilde A$ has a unique representation.

For finite nonempty sets in an abelian group,
$`|C-E|\,|F|\le |C-F|\,|F-E|`$. Indeed fix a representation of each difference in $C-E$ and insert an arbitrary middle point of $F$ in that representation. Apply this successively along $\widetilde A,\gamma\widetilde A,\ldots,\gamma^m\widetilde A$ and use symmetry. All neighboring sumsets have equal cardinality by injectivity of multiplication. Thus

~~~math
               |\widetilde A|^2\le
                     \frac{|\widetilde A+\gamma\widetilde A|^m}
                          {|\widetilde A|^{m-1}} .
~~~

Taking logs proves (1).

## Arbitrary pairs of short integer words

We give a version involving two polynomials $F_1,F_2$ in $\mathbb Z[X]$ of degree at most $r\le n$, satisfying $`\|F_1\|_1+\|F_2\|_1\le\min(B,e^n)`$. Put $a=F_1(\theta)$, $b=F_2(\theta)$ and assume $ab\ne0$. Write $\mathcal R$ for the ring of integers of $\mathbb Q(\theta)$ and $\mathfrak g=a\mathcal R+b\mathcal R$. Define

~~~math
             L(a,b)=\sum_i\ln\max(|a_i|,|b_i|)
                         -\ln[\mathcal R:\mathfrak g] .
~~~

This is the logarithmic projective height multiplied by $d$. If $L(a,b)>0$, then

~~~math
   \boxed{\displaystyle
        \ln|B(X_r A)|\ge\ln |F_1(x)A+F_2(x)A|
             \ge S+\frac{S}{1+\lfloor U/L(a,b)\rfloor}.}            \tag{5}
~~~

Indeed negative coefficients are allowed by symmetry. Equation (2) lifts this particular sumset exactly, and division by $b$ gives the dilation $\gamma=a/b$. If $z=\gamma^m w\ne0$ as before, then the principal ideal of $z$ is divisible by $`(a\mathcal R\,\mathfrak g^{-1})^m`$. To see this, at each prime ideal the valuation of $z$ is at least both zero and $m$ times the difference of the valuations of $a$ and $b$. Thus $|N(z)|\ge(|N(a)|/[\mathcal R:\mathfrak g])^m$. The same product of maxima as in the proof of (1) gives $mL(a,b)\le U$, proving (5) by the same triangle inequality.

For example at $3\le B\le e^n$ and $c=\lfloor (B+1)/2\rfloor$, take $F_1=c X^r$ and $F_2=c-1$. The ideal $\mathfrak g$ is the unit ideal since $\theta$ is a unit. Then

~~~math
                   rH+d\ln(c-1)\le L(a,b)\le rH+d\ln c .
~~~

Hence these two prescribed dilations realize the largest possible height up to $O(d)$, since every admissible pair has $L(a,b)\le rH+d\ln B$ by the coefficient bound. This adds the contributions of shifting and dilation. The bounds (1) and (5) also hold for every nonempty **symmetric subset** of $A$ with $S$ replaced by the logarithm of its size, provided it contains zero for padding. The proof uses only the bound (4) on differences of that subset.

### A bound on every representation count

For arbitrary $m\ge1$, in the lifted sum $\widetilde A+\gamma^m\widetilde A$ the multiplicity of each individual value is at most

~~~math
                      \left(1+e^{(U-mL(a,b))/d}\right)^d .
~~~

In fact embed both entries of a representation in all conjugate coordinates. A difference $(z,-w)$ of two distinct representations satisfies $z=\gamma^m w$, so the product of the coordinatewise maxima is at least $\exp(mL(a,b))$ by the preceding ideal argument. Thus the distance between the representations is at least $\sqrt d\exp(mL(a,b)/d)$ by arithmetic-geometric mean. Their diameter is at most $\sqrt d\exp(U/d)$ by (4). The points all lie in an affine space of real dimension $d$, since multiplication by $\gamma^m$ is real linear in the embedding space. Open balls of radius half the separation bound are disjoint there. Their union has diameter at most the sum of the two displayed distance bounds. Its volume is at most that of a ball of this diameter, by applying Brunn–Minkowski to the difference of the union with itself. Dividing by one ball volume proves the claim.

At $m=1$ this bounds the number of representations of each modular value in $F_1(x)A+F_2(x)A$ by (2). For any integer $m\ge1$ applying the same triangle inequality as above gives

~~~math
        \ln |F_1(x)A+F_2(x)A|-S
              \ge\frac{S-d\ln(1+e^{(U-mL(a,b))/d})}{m}.
~~~

This complements the discrete cutoff in (5) when $S$ is close to $U$.

## When the lower bound has the order of the upper bound

Assume failure of uniform exponential growth, and use the [selection at every small rate](expansion-by-powers-at-every-small-rate.md#selecting-one-input-and-comparing-the-sums) with parameters $\alpha=1/6$, $\beta=1/12$. At the chosen inputs write

~~~math
    y\lt v\le 2y,\qquad
    R=\lfloor y^{-11/12} S/2\rfloor,\qquad
    B=\lceil\exp(y^{-1/6})\rceil,\qquad L=\ln(1/y).
~~~

Then for some absolute $c_0,C_0>0$,

~~~math
 \boxed{\displaystyle
   c_0 S\max\left\{\frac{y^{-1/6}}{\ln n},
           \frac{y^{1/12} H S}{y\,d\ln n}\right\}
   \le \ln\frac{|B(X_R A)|}{|A|}
   \le C_0 y^{1/12}S .}                                               \tag{6}
~~~

Here $t_n\asymp y$, $H\le t_n$, $1\le d\le D\le n$ and $D L\ll y^{1/3} S$ by the selection. Also $S\le U+O(d)$ by packing. To see this, put $C=40000\sqrt{nD/d}$. For each nonzero difference the geometric mean of its conjugate magnitudes is at least one, so the Euclidean distance in all conjugate coordinates is at least $\sqrt d$. With complex pairs counted twice this is a real Euclidean space of dimension $d$. By (4) the lifted points lie in a ball of radius $C\sqrt d$ since zero belongs to the set. Disjoint balls of radius $\sqrt d/2$ give $S\le d\ln(1+2C)\le U+O(d)$. In particular $U\asymp d\ln n$ and $\ln n\gg y^{-1/3} L$. This ensures $B\le e^n$ and $H_{B-1,R}\le d\ln B+RH=o(U)$. Taking $c=B-1$ in (1) proves the lower bound. The upper bound is [the shift estimate (3)](expansion-by-powers-at-every-small-rate.md#a-necessary-condition-in-a-finite-cyclic-group).

In particular, on every subfamily with

~~~math
                      \ln n\le K y^{-1/3} L                           \tag{7}
~~~

for fixed $K$, we have

~~~math
           \ln |A+x^R A|-S\asymp_K y^{1/12} S .                       \tag{8}
~~~

Indeed $d\ln n\ll_K S$ and $H\gg_K y$ by the [degree-dependent height bound (2)](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights), since $\ln d\le\ln n\le K y^{-1/3}L$ and $d\to\infty$. Use (1) with $c=1$ for the lower bound. This conclusion needs only two summands for a gain of the order allowed by the upper estimate for the entire family of shifted sums. The condition (7) has not been established on the selected inputs.

For prescribed shifts with no scalar dilation, a [two-time lattice argument](a-lower-bound-for-sums-of-shifted-full-orbits.md#the-terminal-window-and-a-growing-number-of-summands) gives a more precise asymptotic on a refined selection of widths. The bound (5) applies at every sufficiently large width and to individual polynomial pairs. Neither the lower estimate here nor (8) gives a contradiction to the small-rate upper bound.
