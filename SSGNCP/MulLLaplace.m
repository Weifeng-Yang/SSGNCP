function [Lapk,dma,ma]=MulLLaplace(ngmar)
Lapk={};
num=length(size(ngmar));
    for i=1:3
        Lapk{i}=zeros(size(ngmar,num),size(ngmar,num));
    end
        Lapk{1}=ones(size(Lapk{1}));

        ngtemp=tenmat(ngmar,num);
        ngtemp=double(ngtemp');
        T=1:size(ngtemp,2);
        sizea=size(ngtemp,2);
        T=sort(repmat(T',sizea,1));
        for j=1:sizea
            Ta=T((j-1)*sizea+1:j*sizea);

            Tatemp=ngtemp(:,Ta);
            ngsum1=Tatemp-ngtemp;
            ma(j,:)=double(exp(-vecnorm(ngsum1,2).^2));
            ngsum2(j,:)=ngtemp(:,j)'*ngtemp;
            ngsum3(j,:)=sum(min(ngtemp,Tatemp));
%             ma1(:,j)=double(exp(-vecnorm(ngsum1,2).^2));
        end
        ma=ma-eye(size(ma));
        dma=diag(sum(ma));
        Lapk{2}=dma-ma;
        Lapk{3}=ngsum2;
        Lapk{4}=ngsum3;
%         clear ngs ngsum1 ngtemp 
end






