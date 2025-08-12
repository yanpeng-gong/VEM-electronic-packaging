function GKU = globalKU(node,elem,mat)

sumElem = size(elem,1); % the number of element
sumNode = size(node,1);

elemLen = cellfun('length',elem); 
nnz = sum((2*elemLen).^2);

ii = zeros(nnz,1); jj = zeros(nnz,1); ss = zeros(nnz,1); 

ia = 0;
for n = 1:sumElem
    index = elem{n};

    coor = node(index,:);
    AK = elemKVEMU(mat.E,mat.nu,coor);
    AB = reshape(AK',1,[]);

    % --------- assembly index for ellptic projection -----------
    indexDof = [index, index+sumNode];
    Ndof = length(indexDof);
    ii(ia+1:ia+Ndof^2) = reshape(repmat(indexDof, Ndof, 1), [], 1);
    jj(ia+1:ia+Ndof^2) = repmat(indexDof(:), Ndof, 1);
    ss(ia+1:ia+Ndof^2) = AB(:);
    ia = ia + Ndof^2;

end

GKU = sparse(ii,jj,ss,sumNode*2,sumNode*2);





