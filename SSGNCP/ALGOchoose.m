
% Input.
% var,core    : initial matrix and core tensor
% ngmar       : decomposed tensor
% The remaining parameters are explained the same as the 'main_Run_me' function

% Output.
% cores, vars : Decomposition matrix and core tensor resulting from the final iterative result
% loss:       : Array of loss functions generated during iteration
% tr:         : Runtime array during iteration


function [data,varss]=ALGOchoose(var,ngmar,maxiteropt,Rdims,flag,stopindex,r,alphat,lamda,index)

if(flag==1)
[vars,loss,tr]=L21NMF(var,ngmar,maxiteropt,stopindex,r,1);
varss{1}=vars;
lossdata=loss;
trdata=tr;


elseif(flag==2)
[vars,loss,tr]=L21GSNMF(var,ngmar,maxiteropt,stopindex,r,1);
varss{1}=vars;
lossdata=loss;
trdata=tr;



elseif(flag==3)
[vars,loss,tr]=L1SNCP(var,ngmar,maxiteropt,stopindex,r,1e-4,2);
varss{1}=vars;
lossdata=loss;
trdata=tr;



elseif(flag==4)    
[vars,loss,tr]=SGCP(var,ngmar,maxiteropt,stopindex,r,2);
varss{1}=vars;
lossdata=loss;
trdata=tr;



elseif(flag==5) 
[cores,vars,loss,tr]=MGNTD(var,ngmar,maxiteropt,Rdims,stopindex,r,index);
varss{1}=cores;
varss{2}=vars;
lossdata=loss;
trdata=tr;



elseif(flag==6) 
[cores,vars,loss,tr]=AMGRNTD(var,ngmar,maxiteropt,Rdims,stopindex,r); 
varss{1}=cores;
varss{2}=vars;
lossdata=loss;
trdata=tr;


elseif(flag==7) 
[vars,loss,tr]=L21SSGNCP(var,ngmar,maxiteropt,stopindex,r,0,lamda,0.99);  
varss{1}=vars;
lossdata=loss;
trdata=tr;

elseif(flag==8) 
[vars,loss,tr]=L21SSGNCP(var,ngmar,maxiteropt,stopindex,r,alphat,lamda,0.99);  
varss{1}=vars;
lossdata=loss;
trdata=tr;



   

end


data{1}=lossdata;
data{2}=trdata;



end