% Setup
Ts=0;
Te=1;
DeltaT=0.1;
xMax=5;
yMax=5;
xMin=0;
yMin=0;
DeltaX=0.1;
DeltaY=DeltaX;
x=xMin:DeltaX:xMax;
y=yMin:DeltaY:yMax;
t=Ts:DeltaT:Te;
NumX=numel(x);

% Initialization of u, f, g with zeros and of A and R with auxiliary matrices
u=zeros((NumX-2)*(NumX-2),1);
g2=zeros(2*NumX+2*NumX-4,1);
f2=zeros((NumX-2)*(NumX-2),1);
AHelp1=eye(NumX-2);
AHelp2=4*eye(NumX-2)-diag(ones(NumX-3,1),1)-diag(ones(NumX-3,1),-1);
AHelp3=zeros(NumX-2);
AHelp4=-diag(ones(NumX-3,1),1)-diag(ones(NumX-3,1),-1);
AHelp5=kron(AHelp1,AHelp2);
AHelp6=kron(AHelp4,AHelp1);
A=AHelp5+AHelp6;
R=zeros(numel(f2),numel(g2));

% Setting the 1s in R in the correct places (edge point in g and corresponding point near the edge in f)
for n=1:numel(f2)
    [i,j]=ind2ij(n,NumX-2);
    if i==2
        R(n,ij2indg(1,j,NumX))=1;
    end
    if i==NumX-1
        R(n,ij2indg(NumX,j,NumX))=1;
    end
    if j==2
        R(n,ij2indg(i,1,NumX))=1;
    end
    if j==NumX-1
        R(n,ij2indg(i,NumX,NumX))=1;
    end
end

% Functions f and g see below
% Assignments between indices and coordinates see below

for k=1:numel(t) % Loop over all time steps
for i=2:(NumX-1) % Loop over points in the domain
    for j=2:(NumX-1)
        f2(ij2indf(i,j,NumX))=f(x(i),y(j),t(k)); % Transfer values of f to vector
    end
end
    RHS=R*g2+DeltaX^2*f2; % Resulting equation in FDM
    u=linsolve(A,RHS); % Solve linear system, save result in u
    U=zeros(NumX); % Initialize matrix for displaying u with 0
    for n=1:numel(u) 
        [l,j]=ind2ij(n,NumX-2); % u on the same domain as f
        U(l,j)=u(n); % Fill matrix U with values from vector u
    end
    % Store boundary values of g in vector g2 (not used further) and matrix U
    for l=1:NumX
        g2(ij2indg(l,1,NumX))=g(x(l),y(1),t(k));
        g2(ij2indg(l,NumX,NumX))=g(x(l),y(NumX),t(k));
        U(l,1)=g(x(l),y(1),t(k));
        U(l,NumX)=g(x(l),y(NumX),t(k));
    end
    for l=2:NumX-1
        g2(ij2indg(1,l,NumX))=g(x(1),y(l),t(k));
        g2(ij2indg(NumX,l,NumX))=g(x(NumX),y(l),t(k));
        U(1,l)=g(x(1),y(l),t(k));
        U(NumX,l)=g(x(NumX),y(l),t(k));
    end
% Drawing for each time step
imagesc(U); colormap jet; axis xy; colorbar; clim([-5,5]); % Depending on the test, clim may need to be adjusted
drawnow;
end

function [n] = ij2indf(i,j,a) % Assigns to coordinate its index in f
    n=(i-2)*(a-2)+j-1;
end

function [i,j] =ind2ij(n,a) % Assigns to index in f/u its coordinate
    j=mod(n-1,a)+2;
    i=floor((n-1)/a)+2;
end

function [n] = ij2indg(i,j,max) % Assigns to coordinate its index in g
        if i==1 
            n=j;
        end
        if i==max
            n=max+2*max-4+j;
        end 
        if i<max && i>1
            if j==1
                n=max+2*(i-2)+1;
            end
            if j==max
               n=max+2*(i-2)+2;
            end
        end 
end

function [u] = f(x,y,t) % Example functions
    u=5*x*t;
end
function [u] = g(x,y,t)
    u= -5*x*t - y;
end