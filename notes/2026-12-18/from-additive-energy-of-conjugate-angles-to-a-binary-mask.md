# From additive energy of conjugate angles to a binary mask

Let $r$ distinct contracting conjugates of a unit $\alpha$, closed under conjugation, have the form

~~~math
             z_i=e^{-h_i-2\pi\mathrm i\vartheta_i},\qquad
             h=\sum_i h_i\to0,\qquad
             c h/r\le h_i\le C h/r                                  \tag{1}
~~~

for fixed $c,C>0$. Angles are in turns. Assume separation

~~~math
   \|\vartheta_i-\vartheta_j\|_{\mathbb R/\mathbb Z}\ge\rho/r
      \quad(i\ne j),\qquad
   0<\rho\le1,\qquad \ln(1/\rho)=o(\ln(1/h)).                         \tag{2}
~~~

Round at the contraction scale. Take representatives in $[0,1)$ and set

~~~math
  Q=\lceil r/h\rceil,\qquad A=\{\lfloor Q\vartheta_i\rfloor:1\le i\le r\},
  \qquad E(A)=\#\{(a,b,c,d)\in A^4:a+b=c+d\}.
~~~

These are ordinary integer equalities. Eventually $|A|=r$ by (2). Write $P_\alpha(t)$ for the [sparse pressure](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md), the limiting log per position of the exponential cosine moment at coupling $t$ on the character torus of $\mathbb Z[\alpha]$.

## What the integer test gives

For the mask assertions let $x$ be a nonzero multiplier at an odd prime. Assume $r\ln(1/h)=o(Nh)$ and that all signed returns on the first $N$ powers of $x$ have at most $e^{o(Nh)}$ different readings at $\alpha$. The assertions also hold directly for sums at $\alpha$, without a modular lift. Let $I_s$ be the first $s$ sites of a uniform random permutation and let $q(I_s)$ be the collision probability for two independent fair binary sums there.


* **Small doubling.** If $|A+A|=O(r)$, then $P_\alpha(h)=o(h)$. With the mask assumptions, for every fixed $\epsilon>0$, simultaneously for $0\le s\le N$ with probability at least $1-e^{-c_\epsilon Nh}$,

~~~math
            -\ln q(I_s)\ge \min(s\ln2,Nh)-\epsilon Nh.                 \tag{3}
~~~

* **Large energy.** If $E(A)\ge\delta r^3$ for fixed $\delta>0$, there is a conjugation-invariant sublist of mass $`h'\ge(c/2)\sqrt\delta\, h`$ for which $P_\alpha(h')=o(h')$ and (3) holds with $h'$ replacing $h$. The count $r$ can grow arbitrarily fast in both results.
* **Small energy.** If $E(A)=o(r^3)$, then $P_\alpha(h)=o(h)$. For this conclusion it suffices that the rounded angles be distinct in place of (2).

In each mask assertion $-\ln q$ is a lower bound for the log number of distinct subset sums. The large energy conclusion pays for a sublist. It does not add the mass of different progressions. The small energy assertion only concerns pressure.

The issue for the first two assertions is getting one denominator for many angles. The errors in turns after taking a multiple have to be small **relative to the multiple times the contraction scale**.

## A denominator for a progression of angles

We prove a more general statement. Set $t=h/r$, $Y=\ln(1/h)$. Suppose all the angles lie within $Bt$ in circle distance of

~~~math
       \left\{\sum_{\nu=1}^k n_\nu\beta_\nu:
                    n_\nu\in\mathbb Z,\quad |n_\nu|\le L_\nu\right\},
       \qquad L_\nu\ge1,\qquad \prod_\nu L_\nu\le Ar ,
~~~

where here $A$ denotes a volume factor rather than the set of integers above. Assume $k$ bounded and $A,B\ge1$ with $\ln(AB)=o(Y)$. A translate can be included as a generator of length one. We claim there is an integer $m\ge1$ satisfying

~~~math
 \begin{gathered}
    \Delta=mt\to0,\qquad Y'=\ln(1/\Delta)\le Y+O(1),
    \\ \ln\left(2+\max_i\frac{\|m\vartheta_i\|_{\mathbb R/\mathbb Z}}
                                      {\Delta}\right)=o(Y'),
 \qquad\text{the nearest residues modulo }m\text{ are distinct}.         \tag{4}
 \end{gathered}
~~~

Nearest residues are taken by rounding $m\vartheta_i$ and reducing the result modulo $m$.

In dimension $d=k+1$ consider the lattice

~~~math
    \left(jt,\ (L_\nu(j\beta_\nu-p_\nu))_{\nu=1}^k\right),
             \qquad j\in\mathbb Z,\quad p\in\mathbb Z^k .
~~~

Its covolume is $t\prod L_\nu\le Ah$. Write $\mu_i$ for its successive Euclidean minima and $E_i=\max(0,\ln(1/\mu_i))$, $E_{d+1}=0$. We have $E_1\ge(Y-\ln A)/d-O_d(1)$. Indeed a cube of volume greater than the covolume has two distinct points congruent modulo the lattice, by integrating the number of representatives on a fundamental region.

Here is where the scale $r$ cancels. If a nonzero lattice vector has norm at most

~~~math
                   \sigma=\frac{\rho}{100(k+1+B)},
~~~

then $j\ne0$ and $`\|j\vartheta_i\|_{\mathbb R/\mathbb Z}\le(k+B)\sigma\le\rho/100`$ for every $i$. The $r$ angles thus lie on $|j|$ arcs of length at most $2\rho/(100|j|)$ each. By (2) these arcs contain at most $|j|+r/50$ angles altogether. Hence $|j|\ge r/2$ and the first coordinate has absolute value at least $h/2$. Since $\ln(1/\sigma)=o(Y)$, in particular $E_1\le Y+\ln2$ eventually.


Put $F=1+\ln(A/\sigma)$, so $F=o(Y)$. Some $1\le l\le d$ satisfies

~~~math
                E_l\ge (Y/F)^{1/(2d)}(F+E_{l+1}).
~~~

Indeed if all the inequalities failed, iteration would give $E_1\le d\sqrt{YF}=o(Y)$. Let $U$ be spanned by $l$ independent lattice vectors of length at most $e^{-E_l}$. Denote by $c_1$ the norm of the projection onto $U$ of the first coordinate vector. We claim

~~~math
                         \ln(1/c_1)=o(E_l).                            \tag{5}
~~~

To see this, the ball of radius $\sigma/3$ contains at least $\exp(Y-O_d(F))$ lattice points. In fact, some translate of the ball of radius $\sigma/6$ contains at least its volume divided by the covolume in points, by averaging, and we can subtract one of them. These points in the ball of radius $\sigma/3$ have first coordinates separated by at least $h/2$ by the preceding small-vector argument. They occupy at most $\exp(O_d(1+E_{l+1}))$ translates of $U$. If $l<d$, differences outside $U$ have norm at least $e^{-E_{l+1}}$ by the gap at $l$, so a subdivision of the unit ball into sets of smaller diameter suffices. If $l=d$ there is just one translate. On each translate the first coordinates cover a span of at most $2c_1$. Hence

~~~math
        \exp(Y-O_d(F+E_{l+1}))\le 1+4c_1/h .
~~~

Since $F+E_{l+1}=o(E_l)$ and $E_l\le Y+\ln2$, this proves (5).

In $U$ rescale the projected axis to have first coordinate $b=e^{-E_l/2}$, giving a vector of norm $b/c_1$. Round its coefficients in the chosen short basis to integers. The error in norm is at most $d e^{-E_l}=o(b)$. This gives a lattice vector with first coordinate $\Delta=mt\sim b$ for a positive integer $m$ and all other coordinates bounded by $2b/c_1$. Consequently

~~~math
              \|m\vartheta_i\|_{\mathbb R/\mathbb Z}
                           \le 2kb/c_1+B\Delta .
~~~

Since $Y'\sim E_l/2$ and $\ln B=o(E_l)$, the log bound in (4) follows. The original angular errors after division by $m$ are at most $t\exp(o(Y'))=o(\rho/r)$ by $Y'\le Y+O(1)$. This proves distinctness, and proves (4).

The nearest grid choices respect conjugation. Rescaling the angular errors by $2\pi/t$ gives $\ln(2+\max|w_i|)=o(Y')$. By distinctness the rate per residue is bounded by $C$ in (1). Thus the [angular grid pressure theorem](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md) and the [optimal binary mask theorem](the-optimal-binary-mask-size-on-an-arbitrary-angular-grid.md) apply. This proves both conclusions for the whole list in the progression case.


## Passing from additive counts to a progression

Return to $A$ denoting the integer set. If $|A+A|\le Kr$ for a fixed $K$, [Green and Ruzsa, Theorem 1.1](https://arxiv.org/pdf/math/0505198#page=2) applies in the integers, where the finite subgroup is trivial. It puts $A$ in a translated progression of bounded dimension and volume $O_K(r)$. Divide the generators and offset by $Q$. The error from rounding the angles is at most $1/Q\le t$. This proves the first assertion.

If $E(A)\ge\delta r^3$, apply [Reiher and Schoen, Theorem 1.2](https://arxiv.org/pdf/2308.10245#page=2) with energy parameter $1/\delta$ and error $1/3$. Weakening the resulting factor $2/3$ to $1/2$, we obtain $S\subseteq A$ with $`|S|\ge\sqrt\delta\,r/2`$ and $|S-S|\ll_\delta |S|$. This also gives $|S+S|\ll_\delta|S|$. For the latter implication choose nonempty $X\subseteq S$ minimizing $K=|X-S|/|X|$. For any finite $D$,

~~~math
                    |X-S+D|\le K|X+D|.
~~~

Indeed add the translates by $d\in D$ one at a time. If $X_0+d$ is the part of $X+d$ already covered, then $X_0-S+d$ is covered on the left. Thus the left increment is at most $|X-S|-|X_0-S|\le K(|X|-|X_0|)$. Now take $D=-S$ and use $|S+S|\le|X-S-S|$.

Enclose $S$ in a progression as above. Keep the corresponding conjugates and include their complex conjugates as well. The symmetric progression in the denominator argument already includes negated generators and offsets by allowing negative coefficients. The resulting count $r'$ is comparable to $r$ and its mass $h'$ is at least $`c\sqrt\delta\,h/2`$. Conditions (1), (2), the width condition and the rounding error bound persist with constants depending also on $\delta$. Therefore (4) for the resulting list gives the second assertion.


## The other direction of the energy test

For the small energy case set

~~~math
  f(x)=\frac1h\sum_i \sinh(h_i) P_{h_i}(x-2\pi\vartheta_i),\qquad
             P_s(x)=\frac{\sinh s}{\cosh s-\cos x}.
~~~

Use normalized circle measure. Let $v$ be the projection of $e_0$ onto the real span of the real and imaginary parts of the sequences $(z_i^j)_{j\ge0}$, divided by $1-e^{-2h}$. The [Blaschke comparison (5) and projection calculation](the-fourth-moment-from-products-of-conjugates.md#from-a-sum-of-poisson-kernels-to-a-blaschke-product) give

~~~math
                   h\sum_{j\ge1}v_j^4\ll h^5+h\|f*f\|_2^2.
~~~

This part of the comparison works on any conjugation-invariant list and needs no arithmetic hypothesis on products of roots.

Expand the squared norm by the Poisson convolution identity. The weight on each ordered quadruple is $O_{c,C}(r^{-4})$ times a Poisson kernel of parameter $h_i+h_j+h_k+h_l\asymp 1/Q$ at the angular difference of the pair sums. If the difference of the rounded sums is $u$, the kernel is bounded by

~~~math
                   \frac{O_{c,C}(Q)}{1+\mathrm{dist}(u,Q\mathbb Z)^2}
~~~

since rounding costs at most four in mesh units. At each fixed integer difference the number of quadruples is at most $E(A)$, by Cauchy–Schwarz for the pair-sum counts and their translate. Summing the denominator weights over $|u|\le 2Q$ costs an absolute constant. Hence

~~~math
          h\sum_{j\ge1}v_j^4\ll_{c,C} h^5+E(A)/r^3 .
~~~

When $E(A)=o(r^3)$ the [pressure theorem using the projection fourth moment](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md) gives $P_\alpha(h)=o(h)$. Its proof uses only the chosen contracting coordinates, as in the [sublist application](the-fourth-moment-from-products-of-conjugates.md#a-pressure-bound-for-the-mass-below-the-cutoff).

The hypotheses permit a list much smaller than the degree. They still require comparable rates, and for the progression argument a quantitative spacing bound. The full prime-cycle problem does not assume either property.
