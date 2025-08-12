function[KNew,TNew] = boundaryConditionT(K,T,fixDof1,fixDof2,m)


KNew = K;
TNew = T;

if m == 1

    TNew(fixDof1) = 500;
    TNew(fixDof2) =0;

    fixDof=[fixDof1;fixDof2];

    KNew(fixDof,:) = 0;

    KNew = KNew+sparse(fixDof,fixDof,1,size(K,1),size(K,1));
end
