# Connecting over MCP

```
https://api.bmrb.io/v2/mcp
```

This is the MCP server's endpoint. It needs no authentication. (`/current/mcp` works too, but a fixed
version is safer for a connector you set up once.)

## Adding it to an assistant

Assistants that support remote MCP servers ("connectors") need only the URL above. For example:

- **Claude** (claude.ai and the desktop apps): add a custom connector with the URL.
- **Claude Code**: run

  ```console
  $ claude mcp add --transport http bmrb https://api.bmrb.io/v2/mcp
  ```

- **ChatGPT**: add a connector with the URL (this may need developer mode to be turned on).

The details of these steps change from time to time: see your assistant's documentation on adding a
remote MCP server. The tools only read data, so an assistant may be set to call them without asking
each time.

Then ask a question, such as *"In BMRB, how often do the two sides of Phe and Tyr rings have
different chemical shifts, split by temperature?"* The assistant chooses the tools and their
arguments; the answer it gets includes the provenance of every number, which you can ask it to show.

(mcp-status-page)=
## The status page

[api.bmrb.io/v2/mcp/status](https://api.bmrb.io/v2/mcp/status) describes, for people, what the server
offers: the tools that are available, those being built, and what is planned. With `?format=json` it
gives the same as JSON. Opening `/v2/mcp` in a browser takes you there.

(mcp-protocol)=
## The protocol

For those writing their own client. The server implements MCP's
[Streamable HTTP transport](https://modelcontextprotocol.io/specification/2026-07-28/basic/transports/streamable-http)
in its stateless form, for a server that offers only tools. It speaks both the current version of the
protocol and the older ones that begin with a handshake, on the same URL:

- Each `POST` to the endpoint carries one JSON-RPC 2.0 message, and gets a JSON reply
  (`Content-Type: application/json`). There are no sessions, and no server-sent event streams.
- Notifications, and responses from the client, are answered with `202 Accepted` and no body.
- Batched JSON-RPC requests are not supported.
- A `GET` that asks for an event stream (`Accept: text/event-stream`) is answered with `405`; any other
  `GET` is redirected to the status page. A `DELETE` is answered with `405`.
- **Version `2026-07-28`** has no handshake. Every request gives, in `params._meta`,
  `io.modelcontextprotocol/protocolVersion` and `io.modelcontextprotocol/clientCapabilities`, and
  repeats the version, the method and (for `tools/call`) the tool's name in the headers
  `MCP-Protocol-Version`, `Mcp-Method` and `Mcp-Name`. A header that is missing or doesn't match is
  rejected with `400` and the error `-32020`; an unknown method with `404`.
- **Versions `2025-11-25`, `2025-06-18` and `2025-03-26`** begin with `initialize`: a client that asks
  for one of these gets it, and otherwise gets the newest of them.
- Any other version is rejected with `400` and the error `-32022`, whose `data.supported` lists the
  versions above.

The methods are:

| Method | Result |
|---|---|
| `server/discover` | (`2026-07-28` only.) The supported versions, the server's capabilities and its {ref}`instructions <mcp-instructions>`. |
| `initialize` | (Older versions only.) The protocol version, the server's capabilities (`tools`, with `listChanged` false), `serverInfo`, and the server's {ref}`instructions <mcp-instructions>`. |
| `ping` | (Older versions only.) An empty result. |
| `tools/list` | Every tool, with its `name`, `title`, `description`, `inputSchema` and `annotations` (all are read-only and idempotent). The {doc}`tools` is generated from this list. |
| `tools/call` | Runs a tool with `name` and `arguments`. |

A successful `tools/call` result has the tool's JSON result twice: as `structuredContent`, and as text
in `content[0].text`. A problem the caller can fix, such as an invalid argument, a request that is too
broad, or a busy server, comes back as a result with `isError: true` and the explanation in
`content[0].text`, so that the model can read it and correct its call. An unknown tool name is a
JSON-RPC error (`-32602`), as is an unknown method (`-32601`).

With an older version of the protocol, for example:

```bash
curl -X POST https://api.bmrb.io/v2/mcp -H 'Content-Type: application/json' \
     -d '{"jsonrpc": "2.0", "id": 1, "method": "initialize",
          "params": {"protocolVersion": "2025-06-18", "capabilities": {},
                     "clientInfo": {"name": "example", "version": "1.0"}}}'
```

```text
{"jsonrpc": "2.0", "id": 1, "result": {"protocolVersion": "2025-06-18", "capabilities": {"tools": {"listChanged": false}},
 "serverInfo": {"name": "bmrb", "title": "BMRB", "version": "v2.0", "websiteUrl": "https://api.bmrb.io/v2/mcp/status",
                "icons": [{"src": "https://api.bmrb.io/v2/static/bmrb-mcp-icon-128.png", "mimeType": "image/png", "sizes": ["128x128"]}, ...]},
 "instructions": "These tools read the BMRB ..."}}
```

```bash
curl -X POST https://api.bmrb.io/v2/mcp -H 'Content-Type: application/json' \
     -d '{"jsonrpc": "2.0", "id": 2, "method": "tools/call",
          "params": {"name": "get_entity_sequences", "arguments": {"entry_ids": ["15000"]}}}'
```

```text
{"jsonrpc": "2.0", "id": 2, "result": {"content": [{"type": "text", "text": "{\"entries\":[...]}"}],
 "structuredContent": {"entries": [{"entry_id": "15000", "title": "Solution structure of chicken villin headpiece ...",
 "entities": [...]}], "entries_not_found": [], "provenance": {...}}, "isError": false}}
```

The tools share their limits with the {doc}`HTTP endpoints <http>`: see {ref}`mcp-limits`.
