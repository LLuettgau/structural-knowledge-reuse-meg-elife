function [newX] = scaleFunc(X)
scaleFact = prctile(abs(X(:)),95);
newX = X ./ scaleFact;
end