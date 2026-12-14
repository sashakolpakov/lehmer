# A quadratic exterior label forces a quadratic trace

In the [exterior trace gcd test](a-gcd-fiber-at-the-exterior-trace-gives-a-positive-percentage.md), suppose the label $L(t)$ is quadratic over $\mathbb Q$. Then the exterior trace $t$ is itself quadratic, and
```math
                       t-2\ge(\sqrt{13}-3)/2 .
```
Conversely, when $t$ is quadratic its label is quadratic by the exclusion of rational labels in the gcd test. Thus this identifies the entire class defined by label degree two. The **entire original list** passes the weighted test at odds $1/2$, and at least $\lceil2a/3\rceil$ of its positions have distinct ordinary subset sums at width $a$.

## The coefficient and the masses on a label fiber

Use the notation of the gcd test. Write $s=[\mathbb Q(t):\mathbb Q]$, $x=t-2$, $L=L(t)$, and $q=(a_1+1)/(m-1)$. The [reciprocal trace inequality](one-low-coefficient-of-a-pisot-polynomial-with-trace-and-constant-term-equal-to-its-degree.md#from-one-integer-coefficient-to-a-salem-number) and the integer value of $a_1+1$ give
```math
   a_1+1\le(m+2+1/m)(\theta-m)\lt m+2+1/m,\qquad
   q\le(m+2)/(m-1).
```
Take a fiber of size $f>1$ consisting of the conjugates with label exactly $L$. Put $d_i=2-v_i$ for the $f-1$ compact traces in the fiber. The endpoint identity implies $(m-1)/L\le x-\sum_i d_i$. Summing the positive residues gives $(a_1+1)/L\ge x^2+\sum_i d_i^2$. Therefore
```math
        q\ge\frac{x^2+\sum_i d_i^2}{x-\sum_i d_i}.
        \tag{1}
```
In particular $\sum_i d_i\le x(1-x/q)$. The integer norm of $2-t$ and the arithmetic-geometric mean inequality now give
```math
   1\le x^f (1-x/q)^{f-1}\frac{4^{s-f}}{(f-1)^{f-1}}.
```
The factor depending on $x$ is maximized at $x=fq/(2f-1)$. Consequently
```math
             q\ge4^{1-s/f}\frac{(2f-1)^{2-1/f}}{f}.
             \tag{2}
```

For a quadratic label $s=2f$ by the field tower, and $m\ge 2s-1=4f-1$ by the degree of the trace polynomial. The right side of (2) increases with $f$ at fixed $s/f$, since the logarithmic derivative is $1/f+\log(2f-1)/f^2$. For $f\ge4$ it is at least $7^{7/4}/16>3/2$, whereas $q\le(m+2)/(m-1)\le17/14$.

## Fibers of size three

Here $s=6$. Put $z=\sqrt{d_1d_2}/x$ and $w=2z$. The endpoint identity gives $0<w<1$. The same norm bound gives $x^3 z^2\ge4^{-3}$. Since $d_1+d_2\ge2xz$ and $d_1^2+d_2^2\ge2x^2z^2$, (1) gives
```math
          4q\ge (2/w)^{2/3}\frac{1+w^2/2}{1-w}>5 .
```
For the strict inequality, cube and compare $4(1+w^2/2)^3$ to $125w^2(1-w)^3$. The latter is maximized at $2/5$, with value $108/25$. For $w\ge1/4$ the former is at least $4(33/32)^3>108/25$. For $w\le1/4$ the latter is at most $125(1/4)^2(3/4)^3<4$. Thus $m\ge13$ contradicts $q\le5/4$. The only smaller odd degree allowed is $m=11$.

At $m=11$, the monic trace polynomial $d$ has degree six and equals the minimal polynomial of $t$. Its six roots sum to zero. Indeed the coefficient of $X^{11}$ in $`XA+A^*`$ is $-11+11=0$, and in $X^6d(X+X^{-1})$ this is the coefficient of $Y^5$ in $d$. In the fiber the three nodes sum to $6+x-d_1-d_2>6$, while the other three are all greater than $-2$. This contradicts trace zero. Hence $f=3$ is excluded.

## Fibers of size two

Let $F=\mathbb Q(L)$. The two shifted traces in the exterior fiber are $x$ and $-d_1$. Their sum $a=x-d_1$ and product $b=-x d_1$ are algebraic integers of $F$. Their other conjugates $A,B$ are the sum and product of two distinct numbers in $(-4,0)$. Hence
```math
      0\lt a<1,\quad -8\lt A<0,\qquad -1\lt b<0,\quad 0\lt B<16 .
```
Here $a>0$ follows from the endpoint identity, and $d_1<x<1$. Neither $a$ nor $b$ is rational. Their traces and norms give integers $h,j,c,D_0$ with
```math
      a^2+h a-j=0,\qquad b^2-c b-D_0=0,\qquad
      0\le h\le7,\ 1\le j\le7,\ 0\le c\le15,\ 1\le D_0\le15 .
```
For $h,c$ use $-8<a+A<1$ and $-1<b+B<16$. The common field requires $(h^2+4j)(c^2+4D_0)$ to be a square. The bound $x<1$ implies $1-a+b>0$. The two healthy shifted roots are distinct and greater than $-4$, giving $A^2-4B>0$ and $16+4A+B>0$. Finally $m\ge7$ gives $q\le3/2$, while (1) gives $q\ge a-2b/a$. Applying these necessary inequalities leaves just
```math
       (h,j,c,D_0)=(6,3,10,2).
```
The surviving pair is $a=2\sqrt3-3$, $b=5-3\sqrt3$. The polynomial $Z^2-aZ+b$ has roots $\sqrt3-1$ and $\sqrt3-2$, both already in $F$. This contradicts $s=4$.

The complete finite comparison uses signs of $u+v\sqrt D$ with $u,v$ rational and $D>0$ nonsquare. Opposite signs of $u,v$ are distinguished by $u^2-Dv^2$, so the following PARI/GP certificate uses exact arithmetic throughout.

```gp
qsign(f,D)={
  my(g=lift(f),u=polcoef(g,0),v=polcoef(g,1));
  if(u*v>=0,return(sign(u+v)));
  sign(u)*sign(u^2-D*v^2)
};
survivors()={
  my(rows=List());
  for(h=0,7,for(j=1,7,
    my(D=h^2+4*j); if(issquare(D),next);
    my(z=Mod(x,x^2-D),a=(-h+z)/2,A=-h-a);
    if(qsign(1-a,D)<=0 || qsign(A+8,D)<=0,next);
    for(c=0,15,for(d=1,15,
      my(E=c^2+4*d,k); if(!issquare(D*E,&k),next);
      my(b=(c-k*z/D)/2,B=c-b);
      if(qsign(b+1,D)<=0 || qsign(16-B,D)<=0,next);
      if(qsign(1-a+b,D)<=0 || qsign(A^2-4*B,D)<=0,next);
      if(qsign(16+4*A+B,D)<=0 || qsign(3*a-2*a^2+4*b,D)<0,next);
      listput(rows,[h,j,c,d])
    ))
  ));
  Vec(rows)
};
if(survivors()!=[[6,3,10,2]],error("quadratic fibers"));
```

The exclusions leave $f=1$ and $s=2$. The conjugate $x'$ of $x$ lies in $(-4,0)$, so $x^2+hx-j=0$ with $h=-x-x'\le3$ and integer $j=-xx'\ge1$. It follows that $x^2+3x\ge1$, proving the stated trace bound.

## The sharp trace bound and the original positions

Equality in the trace bound occurs. The larger root of $Y^2-Y-3$ is $t=(1+\sqrt{13})/2$, the trace of the signed Salem quartic $X^4-X^3-X^2-X+1$. Its smaller trace is in $(-2,2)$, and the [odd pinned construction](one-low-coefficient-of-a-pisot-polynomial-with-trace-and-constant-term-equal-to-its-degree.md#realizing-every-sufficiently-large-degree) realizes this $t$. Its label is quadratic by the preceding classification.

For every input in the class $t\ge(1+\sqrt{13})/2>23/10>17/10+10/17$, so $b>17/10$. To obtain distinct sums take the positions congruent to zero or one modulo three. At each selected position the sum of the preceding selected powers, divided by the present power, is at most $(b^2+1)/(b^3-1)<1$, since $(17/10)^3-(17/10)^2>2$. The largest differing site distinguishes each pair of subsets.

For the weighted test take all sites. If a positive target $y$ has a representation with largest site $i$, it satisfies $b^i\le y<b^{i+1}/(b-1)$. The interval for $i$ has length $\log_b(b/(b-1))<2$ since $b>17/10>(1+\sqrt5)/2$. Thus at most two sites can serve as the largest one. Each choice contributes its factor $1/2$, and induction on the remaining prefix bounds the total weight of all representations by one, including the empty representation when the remaining target is zero. This argument applies at the real root. The [signed equality transfer](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix) gives the claimed bounds on the marked prime prefixes.
