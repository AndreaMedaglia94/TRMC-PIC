function [x1,x2,x3] = AdjustNi(N,p1,p2,p3)

% Ideal real values
r = N * [p1,p2,p3];

% Initial rounding
x = floor(r);

% Remaining particles
missing = N - sum(x);

% Largest remainder correction
[~,idx] = sort(r - x,'descend');
x(idx(1:missing)) = x(idx(1:missing)) + 1;

% Enforce even x2
if mod(x(2),2) == 1
    if x(1) > x(3)
        x(1) = x(1) + 1;
        x(2) = x(2) - 1;
    else
        x(3) = x(3) + 1;
        x(2) = x(2) - 1;
    end
end

% Output

x1 = x(1);
x2 = x(2);
x3 = x(3);

end