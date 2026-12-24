function HVC = CalHVC(data,PopNum)
    ref = max(data,[],1) + 1;
    if exist('stk_dominatedhv','file') == 0
        HVC = exclusiveVolumes(data,ref);
        return
    end

    HVC = zeros(1,PopNum);

    for i=1:PopNum
        data1 = data;
        s = data1(i,:);
        data1(i,:)=[];
        data1 = max(s,data1);        
        HVC(1,i) = prod(ref-s)-stk_dominatedhv(data1,ref); 
    end
end

function h = exclusiveVolumes(P,ref)
% Exact hypervolume contributions for minimization, without the STK MEX.
    [n,m] = size(P);
    h = zeros(1,n);
    if m > 3
        % Slice the last coordinate and accumulate each active point's share.
        [t,order] = sort(P(:,m));
        widths = diff([t;ref(m)]);
        for i = 1:n
            if widths(i) > 0
                a = order(1:i);
                h(a) = h(a) + widths(i)*exclusiveVolumes(P(a,1:m-1),ref(1:m-1));
            end
        end
        return
    end

    % In each xy cell only the interval between the two smallest active
    % z values is exclusive to one point. Equal minima contribute zero.
    [x,ix] = sort(P(:,1));
    [y,iy] = sort(P(:,2));
    dx = diff([x;ref(1)]);
    dy = diff([y;ref(2)]);
    active = false(n,1);
    for i = 1:n
        active(ix(i)) = true;
        if dx(i) == 0
            continue
        end
        low = ref(3);
        second = low;
        owner = 0;
        for j = 1:n
            k = iy(j);
            if active(k)
                z = P(k,3);
                if z < low
                    second = low;
                    low = z;
                    owner = k;
                elseif z < second
                    second = z;
                end
            end
            if owner > 0
                h(owner) = h(owner) + dx(i)*dy(j)*(second-low);
            end
        end
    end
end
