function [damage, domainViolation] = fatigue_damage(a,bins,beta,Scorr,fat,parameters)
if nargin<5, fat=45; end
if nargin<6, parameters=struct; end
validateattributes(a,{'numeric'},{'real','finite'},mfilename,'a');
validateattributes(bins,{'numeric'},{'2d','real','finite'},mfilename,'bins');
assert(size(bins,2)==3,'Fatigue:SpectrumShape','BINS must be N-by-3.');
validateattributes(beta,{'numeric'},{'real','finite','positive'},mfilename,'beta');
assert(isscalar(beta)||isequal(size(beta),size(a)),'Fatigue:BetaShape','BETA shape differs from A.');
validateattributes(Scorr,{'numeric'},{'scalar','real','finite','positive'},mfilename,'Scorr');
assert(all(bins(:,2)>=0)&all(bins(:,3)>=0),'Fatigue:InvalidSpectrum','Negative range or count.');
[logA3,logA5]=fatigue_intercepts(fat,parameters);
bins=bins(bins(:,3)>0,:); shape=size(a); values=double(a(:));
if isscalar(beta), bv=repmat(double(beta),numel(values),1);else,bv=double(beta(:));end
damage=zeros(size(values));domainViolation=false(size(values));
if ~isempty(bins)
    block=max(1,floor(2e6/size(bins,1)));
    for first=1:block:numel(values)
        ix=first:min(first+block-1,numel(values));
        den=1-max(values(ix).*bins(:,1)'/Scorr,0);
        invalid=any(den<=0|~isfinite(den),2);
        domainViolation(ix)=invalid;damage(ix(invalid))=Inf;
        valid=~invalid;
        if any(valid)
            jx=ix(valid);
            x=bv(jx).*abs(values(jx)).*bins(:,2)'./den(valid,:);
            knee=10^((logA5-logA3)/2);g=zeros(size(x));low=x<=knee;
            g(low)=x(low).^5/10^logA5;g(~low)=x(~low).^3/10^logA3;
            damage(jx)=g*bins(:,3);
        end
    end
end
damage=reshape(damage,shape);domainViolation=reshape(domainViolation,shape);
end
