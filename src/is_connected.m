function [ok, reached] = is_connected(nb, branch)
%IS_CONNECTED  Breadth-first search: is every bus reachable from bus 1?
%
%   [ok, reached] = is_connected(nb, branch)
%
%   Purpose
%     Checks network connectivity over in-service branches before a power
%     flow is attempted. A branch outage that splits the network creates
%     an island without a slack bus, where the power-flow equations have
%     no solution, so such cases must be skipped.
%
%   Inputs
%     nb      number of buses (numbered 1..nb)
%     branch  MATPOWER branch matrix (BR_STATUS in column 11)
%
%   Outputs
%     ok       true if all buses are connected
%     reached  nb x 1 logical, buses reachable from bus 1
%
%   Plain BFS on an adjacency list; no graph toolbox, so it runs in Octave.

on = branch(:, 11) > 0;
f  = branch(on, 1);
t  = branch(on, 2);
A  = sparse([f; t], [t; f], 1, nb, nb);   % undirected adjacency

reached = false(nb, 1);
queue = 1;
reached(1) = true;
while ~isempty(queue)
    k = queue(1);
    queue(1) = [];
    nbrs = find(A(:, k));
    nbrs = nbrs(~reached(nbrs));
    reached(nbrs) = true;
    queue = [queue; nbrs(:)]; %#ok<AGROW>
end
ok = all(reached);
end
