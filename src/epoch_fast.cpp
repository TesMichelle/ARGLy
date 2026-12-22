#include "epoch_model.h"
#include <bit>
#include <algorithm>
#include <cmath>
#include <complex>
#include <numeric>
#include <stdexcept>

namespace epochfit {
namespace {
using Vec = std::vector<double>;
using Z = std::complex<double>;
using CVec = std::vector<Z>;
double dot(const Vec& a,const Vec& b) {
    return std::inner_product(a.begin(),a.end(),b.begin(),0.);
}
struct Moments {
    Vec mu, joint;
    explicit Moments(size_t m):mu(m),joint(m*m) {}
};

// Two principal directions of a PSD Gram matrix. Reorthogonalize the
// second direction on every power step. A rank-one matrix needs no second axis.
Vec direction(const Vec& q,size_t m,const Vec& first={}) {
    Vec v(m,1.),w(m);
    if(!first.empty()) {
        double largest=0;
        size_t pivot=0;
        for(size_t i=0;i<m;++i) {
            double residual=q[i*m+i]-first[i]*first[i];
            if(residual>largest){largest=residual;pivot=i;}
        }
        if(largest<=1e-14*dot(first,first))return Vec(m);
        std::fill(v.begin(),v.end(),0.);
        v[pivot]=1;
    }
    const double scale=dot(first,first);
    for(int it=0;it<32;++it) {
        for(size_t i=0;i<m;++i)
            w[i]=std::inner_product(v.begin(),v.end(),q.begin()+i*m,0.);
        if(scale>0) {
            double c=dot(w,first)/scale;
            for(size_t i=0;i<m;++i)w[i]-=first[i]*c;
        }
        const double norm=std::sqrt(dot(w,w));
        if(norm<=1e-15*scale)return Vec(m);
        for(double& x:w)x/=norm;
        const double change=std::abs(1-dot(w,v));
        v.swap(w);
        if(it && change<1e-14)break;
    }
    double lambda=0;
    for(size_t i=0;i<m;++i)
        lambda+=v[i]*std::inner_product(v.begin(),v.end(),q.begin()+i*m,0.);
    for(double& x:v)x*=std::sqrt(std::max(0.,lambda));
    return v;
}

// Positive half of the standard normal Gauss-Hermite rules plus zero.
// Nodes include sqrt(2) for the characteristic function, weights sum
// to one after reflection. Generated with numpy.hermite_e.hermegauss.
struct Node {double x,w;};
constexpr Node rule19[] = {
    {0, 0.28377319275152091},
    {1.0070403268477766, 0.22094171219914355},
    {2.0207367742686229, 0.10360365727614425},
    {3.0483412387870663, 0.028666691030118489},
    {4.0984634197012388, 0.0045072354203420407},
    {5.1822675795890856, 0.00037850210941426879},
    {6.3156976366952051, 1.535114595466668e-05},
    {7.5243747039280402, 2.5322200320928961e-07},
    {8.8570656132075598, 1.2203708484474755e-09},
    {10.440543381074965, 7.4828300540572025e-13},
};
constexpr Node rule9[] = {
    {0, 0.40634920634920629},
    {1.4471020375056753, 0.24409750289493945},
    {2.9371065784333363, 0.049916406765217865},
    {4.5331611690636864, 0.0027891413212317688},
    {6.3819864035630554, 2.23458440077466e-05},
};
constexpr Node rule39[] = {
    {0, 0.19940865344744044},
    {0.70707169399265868, 0.17611902770144996},
    {1.4152665466971448, 0.12124212806312451},
    {2.1257311345623573, 0.0649015745831691},
    {2.8396603153714715, 0.026906241483958124},
    {3.5583251657086277, 0.008588083029362233},
    {4.2831060239737599, 0.0020938374388806552},
    {5.0155333877826394, 0.00038593816976903678},
    {5.7573406227499104, 5.3077421124171891e-05},
    {6.5105344719844584, 5.3565849013735397e-06},
    {7.2774928497490725, 3.8841182837132927e-07},
    {8.0611056292049366, 1.9698729205993691e-08},
    {8.8649857651860753, 6.7486463647877658e-10},
    {9.6938011374870516, 1.4917200104489094e-11},
    {10.553826630460854, 1.9987266806237283e-13},
    {11.453930903564212, 1.4861295877332498e-15},
    {12.407515995456219, 5.3707014584627997e-18},
    {13.436877012888184, 7.5924505422064114e-21},
    {14.585267341731445, 2.7847875052254646e-24},
    {15.966069545439563, 9.4433445750631152e-29},
};
constexpr Node rule17[] = {
    {0, 0.2995383701266055},
    {1.0632660026853096, 0.22670630846897694},
    {2.1352974514869012, 0.09740637116272112},
    {3.225848628442463, 0.023086657025710972},
    {4.347005653333242, 0.0028589460622846195},
    {5.5155258314077775, 0.00016849143155133842},
    {6.7578641822829892, 4.0126794479798446e-06},
    {8.1238933517509491, 2.8080161179305661e-08},
    {9.7426903873488087, 2.5843149193748673e-11},
};

// For a given quadrature node the conditional bit means u are complex.
// P(u) is the edge expansion of prod(1 + t_ij z_i z_j) through two
// distinct edges. Repeated vertices use z_i^2=z_i. Its multilinearity
// gives E[z_i P]=u_i P+v_i P_i and the analogous mixed second moment.
struct Integral {
    const Vec &a,&b,&t,&prob;
    double y0,y1;
    size_t m;
    CVec u,v,s,g;
    Moments* out;
    double mass=0,absolute=0;
    Integral(const Vec& a,const Vec& b,const Vec& t,const Vec& prob,
             double y0,double y1,Moments* out):
        a(a),b(b),t(t),prob(prob),y0(y0),y1(y1),m(a.size()),
        u(m),v(m),s(m),g(m),out(out) {}
    void node(double x,double y,double weight) {
        Z w=std::polar(weight,-x*y0-y*y1);
        for(size_t i=0;i<m;++i) {
            Z z=std::polar(prob[i],x*a[i]+y*b[i]);
            Z factor=(1-prob[i])+z;
            w*=factor;
            u[i]=z/factor;
            v[i]=u[i]*(1.-u[i]);
        }
        Z linear=0,extra=0;
        for(size_t i=0;i<m;++i) {
            Z sum=0,squared=0;
            for(size_t j=0;j<m;++j) {
                Z term=u[j]*t[i*m+j];
                sum+=term;
                squared+=term*term;
            }
            s[i]=sum;
            linear+=.5*u[i]*sum;
            extra+=.5*v[i]*(sum*sum-squared)-.25*u[i]*u[i]*squared;
        }
        Z P=1.+linear+.5*linear*linear+extra;
        mass+=(w*P).real();
        absolute+=std::abs(w*P);
        if(!out)return;
        for(size_t i=0;i<m;++i) {
            g[i]=(1.+linear)*s[i]+(.5-u[i])*s[i]*s[i];
            for(size_t j=0;j<m;++j) {
                double d=t[i*m+j];
                g[i]+=d*v[j]*s[j]-d*d*(.5*u[j]*u[j]+u[i]*v[j]);
            }
            out->mu[i]+=(w*(u[i]*P+v[i]*g[i])).real();
        }
        for(size_t i=0;i<m;++i)for(size_t j=0;j<i;++j) {
            double d=t[i*m+j];
            Z mixed=d*(1.+linear+(1.-2.*u[i])*s[i]+(1.-2.*u[j])*s[j])
                -d*d*(u[i]+u[j]-2.*u[i]*u[j]);
            for(size_t k=0;k<m;++k)mixed+=v[k]*(t[i*m+k]*t[j*m+k]);
            Z moment=u[i]*u[j]*P+v[i]*u[j]*g[i]+v[j]*u[i]*g[j]+v[i]*v[j]*mixed;
            out->joint[i*m+j]+=(w*moment).real();
        }
    }
    template<size_t N,size_t K>
    void integrate(const Node (&xs)[N],const Node (&ys)[K]) {
        // Simultaneous sign reversal conjugates the integrand.
        for(auto x:xs)for(auto y:ys) {
            double weight=x.w*y.w;
            node(x.x,y.x,weight*((x.x || y.x)?2:1));
            if(x.x && y.x)node(x.x,-y.x,2*weight);
        }
    }
};

// Bounded exact fallback without a scenario cache. Use a common shift
// for the mass and both moments even when individual scores overflow exp.
double exact(const Vec& q,const Vec& h,Moments* out) {
    size_t m=h.size();
    if(m>16)throw std::runtime_error("--fast unstable integral on a large tree; narrow the parameter bounds or use exact ECME");
    if(out)*out=Moments(m);
    Vec score(size_t(1)<<m);
    double peak=0;
    for(size_t mask=1;mask<score.size();++mask) {
        size_t i=std::countr_zero(mask),rest=mask&(mask-1);
        double value=score[rest]+h[i]-q[i*m+i];
        for(size_t bits=rest;bits;bits&=bits-1)value-=2*q[i*m+std::countr_zero(bits)];
        score[mask]=value;
        peak=std::max(peak,value);
    }
    double total=0;
    for(size_t mask=0;mask<score.size();++mask) {
        double w=std::exp(score[mask]-peak);
        total+=w;
        if(!out)continue;
        for(size_t bits=mask;bits;bits&=bits-1) {
            size_t i=std::countr_zero(bits);
            out->mu[i]+=w;
            for(size_t k=bits;k;k&=k-1) {
                size_t j=std::countr_zero(k);
                out->joint[i*m+j]+=w;
                if(i!=j)out->joint[j*m+i]+=w;
            }
        }
    }
    if(out) {
        for(auto& x:out->mu)x/=total;
        for(auto& x:out->joint)x/=total;
    }
    return peak+std::log(total);
}
double softplus(double x) {return std::max(x,0.)+std::log1p(std::exp(-std::abs(x)));}
double fourier(const Vec& q,const Vec& h,Moments* out) {
    const size_t m=h.size();
    Vec a=direction(q,m),b=direction(q,m,a),field(m),t(m*m),prob(m);
    const double scale=dot(a,a);
    if(scale>8 && m<=16)return exact(q,h,out);
    for(size_t i=0;i<m;++i) {
        field[i]=h[i]-q[i*m+i]+a[i]*a[i]+b[i]*b[i];
        for(size_t j=0;j<i;++j)
            t[i*m+j]=t[j*m+i]=std::expm1(-2*(q[i*m+j]-a[i]*a[j]-b[i]*b[j]));
    }
    // Real exponential tilt, optimized in two dimensions. This changes
    // the quadrature error but preserves the underlying Gaussian identity.
    auto objective=[&](double x,double y) {
        double f=x*x+y*y;
        for(size_t i=0;i<m;++i)f+=softplus(field[i]-2*(x*a[i]+y*b[i]));
        return f;
    };
    double x=0,y=0;
    for(int it=0;it<40;++it) {
        double gx=x,gy=y,xx=1,xy=0,yy=1;
        for(size_t i=0;i<m;++i) {
            double z=std::exp(-softplus(2*(x*a[i]+y*b[i])-field[i]));
            double v=2*z*(1-z);
            gx-=a[i]*z;gy-=b[i]*z;
            xx+=v*a[i]*a[i];xy+=v*a[i]*b[i];yy+=v*b[i]*b[i];
        }
        if(gx*gx+gy*gy<1e-20)break;
        double det=xx*yy-xy*xy,dx=(yy*gx-xy*gy)/det,dy=(xx*gy-xy*gx)/det;
        double step=1,old=objective(x,y);
        while(step>1e-10 && objective(x-step*dx,y-step*dy)>old-.1*step*(gx*dx+gy*dy)+1e-13)
            step*=.5;
        x-=step*dx;y-=step*dy;
    }
    for(size_t i=0;i<m;++i)prob[i]=std::exp(-softplus(2*(x*a[i]+y*b[i])-field[i]));
    Integral integral(a,b,t,prob,x,y,out);
    if(scale>4)integral.integrate(rule39,rule17);
    else integral.integrate(rule19,rule9);
    double mass=integral.mass;
    if(!std::isfinite(mass) || !(mass>1e-10*integral.absolute))return exact(q,h,out);
    if(out) {
        for(size_t i=0;i<m;++i) {
            double z=out->mu[i]/mass;
            if(!std::isfinite(z) || z< -1e-7 || z>1+1e-7)
                throw std::runtime_error("--fast invalid marginal probability; use exact ECME");
            out->joint[i*m+i]=out->mu[i]=std::clamp(z,0.,1.);
            for(size_t j=0;j<i;++j) {
                double lo=std::max(0.,out->mu[i]+out->mu[j]-1);
                double hi=std::min(out->mu[i],out->mu[j]);
                double v=out->joint[i*m+j]/mass;
                if(!std::isfinite(v) || v<lo-1e-7 || v>hi+1e-7)
                    throw std::runtime_error("--fast invalid joint probability; use exact ECME");
                out->joint[i*m+j]=out->joint[j*m+i]=std::clamp(v,std::min(lo,hi),hi);
            }
        }
    }
    return objective(x,y)+std::log(mass);
}
}

double Ensemble::compact_tree(const TreeCache& tree,size_t boundary,double time,
    double p,Sufficient* result,double weight) const {
    // times[first] is the first event/epoch edge at or below S. Events
    // exactly at S are structured, those exactly at T are all-base.
    const size_t first=moving_split()
        ?std::lower_bound(tree.times.begin(),tree.times.end(),current_split_,
                          std::greater<double>())-tree.times.begin():0;
    const size_t m=first?tree.totals[first-1][0]:tree.families;
    if(m>Vec().max_size()/m)throw std::length_error("--fast matrix too large");
    Vec q(m*m),h(m),b(m,1);
    double ll=tree.root_log_likelihood+tree.tail_prefix;
    size_t event=0;
    std::vector<unsigned> owners;
    const auto* family=&tree.event_family;
    if(moving_split()) {
        // Replace the all-base contribution on (S, HI] by the fixed
        // ancestral density, including the fractional interval above S.
        for(size_t j=0;j<first;++j) {
            const auto [k,c]=tree.totals[j];
            const double n=base_sizes_[tree.epochs[j][0]];
            const double dt=tree.times[j]-std::max(current_split_,tree.times[j+1]);
            ll+=c*std::log(n/base_size_)-.5*k*(k-1.)*dt*(.5/base_size_-.5/n);
        }
        // Every skipped event introduced one label. Below S we identify
        // the two child labels again, recursively, at no cost in scenarios.
        const size_t last=tree.totals[boundary-1][0];
        std::vector<unsigned> parent(last);
        std::iota(parent.begin(),parent.begin()+m,0u);
        owners.reserve(last-m);
        for(size_t id=m;id<last;++id) {
            parent[id]=parent[tree.event_family[id-tree.families]];
            owners.push_back(parent[id]);
        }
        family=&owners;
    }
    const size_t start=first && tree.times[first]<current_split_?first-1:first;
    for(size_t j=first;j<boundary;++j)
        for(unsigned l=0;l<tree.totals[j][1];++l)++b[(*family)[event++]];
    const Vec migration_counts=b;
    // Integrate from T up to S. At a coalescence b changes by a unit
    // vector e_i. Add the suffix weight times (b+e_i)(b+e_i)' - bb'
    // to just row/column i. The remaining all-ones term is rank one.
    double linear=0,factor=0;
    for(size_t j=boundary;j-->start;) {
        const auto [e0,e1]=tree.epochs[j];
        const double r0=.5/base_sizes_[e0],r1=.5/sizes_[e1];
        const auto [k,c]=tree.totals[j];
        const double dt=std::min(current_split_,tree.times[j])-std::max(time,tree.times[j+1]);
        linear+=.5*dt*((2.*k-1)*r0+r1);
        factor+=.5*dt*(r0+r1);
        if(j<first)continue;
        for(unsigned l=0;l<c;++l) {
            size_t i=(*family)[--event];
            h[i]+=linear+std::log(r1/r0);
            --b[i];
            q[i*m+i]+=factor;
            for(size_t r=0;r<m;++r) {
                q[i*m+r]+=factor*b[r];
                q[r*m+i]+=factor*b[r];
            }
        }
    }
    for(double& x:q)x+=factor;
    for(double& x:h)x+=linear;
    Moments moments(result?m:0);
    if(p==1) {
        ll+=std::accumulate(h.begin(),h.end(),0.)-std::accumulate(q.begin(),q.end(),0.);
        std::fill(moments.mu.begin(),moments.mu.end(),1.);
        std::fill(moments.joint.begin(),moments.joint.end(),1.);
    } else if(p>0) {
        const double log_base=std::log1p(-p),logit=std::log(p)-log_base;
        ll+=tree.totals[boundary-1][0]*log_base;
        for(size_t i=0;i<m;++i)h[i]+=migration_counts[i]*logit;
        ll+=m<9?exact(q,h,result?&moments:nullptr):fourier(q,h,result?&moments:nullptr);
    }
    if(!result)return ll;
    // Maintain v=M b. On adding a descendant of i, the new ghost
    // pairs have expected count v_i, including the same-family pairs.
    Vec v(m);
    double ghost=0,ghost_pairs=0;
    for(size_t i=0;i<m;++i) {
        ghost+=moments.mu[i];
        for(size_t l=0;l<m;++l)v[i]+=moments.joint[i*m+l];
        for(size_t l=0;l<i;++l)ghost_pairs+=moments.joint[i*m+l];
    }
    event=0;
    for(size_t j=start;j+1<tree.times.size();++j) {
        auto [k,c]=tree.totals[j];
        auto [e0,e1]=tree.epochs[j];
        if(j<first)c=0;
        const double high=std::min(current_split_,tree.times[j]);
        const double dt=high-tree.times[j+1];
        double all_pairs=.5*k*(k-1.);
        double gc=0,base=all_pairs*dt;
        if(j<boundary) {
            for(unsigned l=0;l<c;++l) {
                size_t i=(*family)[event++];
                gc+=moments.mu[i];
                ghost+=moments.mu[i];
                ghost_pairs+=v[i];
                for(size_t r=0;r<m;++r)v[r]+=moments.joint[i*m+r];
            }
            const double above=high-std::max(time,tree.times[j+1]);
            result->exposure[e1]+=weight*above*ghost_pairs;
            result->coalescences[e1]+=weight*gc;
            base-=above*((k-1.)*ghost-ghost_pairs);
        }
        result->base_exposure[e0]+=weight*std::max(0.,base);
        result->base_coalescences[e0]+=weight*(c-gc);
    }
    return ll;
}
}
