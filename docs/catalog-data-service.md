# 轨道数据服务的部署与运维

本文记录 `data.cislunarspace.cn` 的部署拓扑、单元文件、证书、同步与排错。读者是维护者。仓库不保存任何密钥。

## 拓扑

| 位置 | 作用 | 端口 |
|---|---|---|
| local-server（本机 po3-PR2012AT） | 只读 HTTP 服务，绑定回环 | 127.0.0.1:18090 |
| local-server 到 jump | 用户级 systemd 反向 SSH 隧道 | jump 127.0.0.1:17864 到本机 127.0.0.1:18090 |
| jump | nginx 终止 TLS 并反向代理隧道端口 | 公网 443 |
| DNS | `data.cislunarspace.cn` 的 A 记录指向 jump 的公网地址 | 106.54.4.220 |

服务只监听回环，外部流量只能经 jump 的 nginx 进入。应用与 nginx 两层都只放行 GET 与 HEAD。

隧道端口 17864 已避开 station 的 17861 与 mineru 的 17862、17863。新增隧道时先查 `ss -ltn`，不要复用其他机器的回环端口，否则对方带 `ExitOnForwardFailure=yes` 的隧道会被断开。

## 目录与版本

部署目录：

```text
~/services/e2m2e-catalog/
├── src/                仓库工作树，提供 .venv 与 datasets/catalog_baseline
└── data/               发布根目录
    ├── releases/
    │   └── <dataset_version>/
    │       ├── manifest.json
    │       ├── index.json
    │       ├── catalog/           v2 记录目录
    │       ├── catalog.zip
    │       ├── baseline/          v1 基线束
    │       └── baseline.zip
    └── current -> releases/<dataset_version>
```

数据集版本取 `<基线版本>+<来源提交前 12 位>`，例如 `5.9.13+b2a6eb4cb74d`。源目录有未提交改动时，版本再附加 `-src` 与源文件内容摘要前 8 位。清单是服务与客户端的共同入口，记录版本、来源、内容摘要、记录数、族数与归档校验和。同版本已存在但源内容摘要不同时，构建直接报错，不静默复用旧数据。发布目录只增不改，回滚是切换 `current` 软链。默认保留最近 5 版。

## 首次部署

以下命令在 local-server 上执行。

1. 准备源码与虚拟环境。clone 仓库到 `~/services/e2m2e-catalog/src`，按仓库的 `make dev` 准备依赖与 Rust 扩展。CSPICE 与内核可从已有开发目录软链，避免重复下载。clone 需要自建 GitLab 的访问权限。

   ```bash
   mkdir -p ~/services/e2m2e-catalog
   git clone https://gitlab.cislunarspace.cn/cislunarspace/e2m2e.git \
       ~/services/e2m2e-catalog/src
   ln -s ~/codes/e2m2e/.cspice ~/services/e2m2e-catalog/src/.cspice
   ln -s ~/codes/e2m2e/kernels ~/services/e2m2e-catalog/src/kernels
   make -C ~/services/e2m2e-catalog/src dev
   ```

   没有现成的开发目录可软链时，去掉两条 `ln` 命令，`make dev` 会自行下载 CSPICE 与内核。

2. 构建第一个发布版本：

   ```bash
   cd ~/services/e2m2e-catalog/src
   .venv/bin/python -m e2m2e.api.catalog_release \
       --source datasets/catalog_baseline \
       --root ~/services/e2m2e-catalog/data \
       --keep 5
   ```

   命令输出清单 JSON，并在 `~/services/e2m2e-catalog/data/current` 生成软链。

3. 安装三个用户单元。内容见下一节，写入 `~/.config/systemd/user/`，然后：

   ```bash
   systemctl --user daemon-reload
   systemctl --user enable --now catalog-data.service catalog-data-tunnel.service
   systemctl --user enable catalog-data-sync.service
   loginctl enable-linger "$USER"
   ```

   `catalog-data-sync.service` 是一次性单元，启用后只在开机时运行一次，平时由维护者用 `systemctl --user start catalog-data-sync.service` 触发重建。

4. 在 jump 上先写入只含 80 端口 ACME 挑战的临时 vhost 并 reload，签发证书后再换成完整 vhost。命令见证书与 nginx 两节。

5. 确认 DNS。`dig +short data.cislunarspace.cn` 应返回 106.54.4.220，否则在 DNS 服务商添加 A 记录。

6. 验证：

   ```bash
   curl -sS https://data.cislunarspace.cn/healthz
   curl -sS https://data.cislunarspace.cn/v1/manifest
   ```

## 用户单元

### catalog-data.service

```ini
[Unit]
Description=e2m2e catalog read-only data service
After=network-online.target
Wants=network-online.target

[Service]
Type=simple
WorkingDirectory=%h/services/e2m2e-catalog/src
Environment=PYTHONUNBUFFERED=1
ExecStart=%h/services/e2m2e-catalog/src/.venv/bin/python -m e2m2e.api.catalog_service --dataset-root %h/services/e2m2e-catalog/data/current --host 127.0.0.1 --port 18090
Restart=always
RestartSec=5
TimeoutStopSec=10

[Install]
WantedBy=default.target
```

### catalog-data-tunnel.service

```ini
[Unit]
Description=e2m2e catalog reverse tunnel to jump 127.0.0.1:17864
After=network-online.target catalog-data.service
Wants=network-online.target
StartLimitIntervalSec=0

[Service]
Type=simple
ExecStart=/usr/bin/ssh -N -T -i %h/.ssh/thinkstation.pem -o IdentitiesOnly=yes -o BatchMode=yes -o ConnectTimeout=15 -o ExitOnForwardFailure=yes -o ServerAliveInterval=30 -o ServerAliveCountMax=3 -o TCPKeepAlive=yes -o StrictHostKeyChecking=accept-new -R 127.0.0.1:17864:127.0.0.1:18090 ubuntu@106.54.4.220
Restart=always
RestartSec=5
SuccessExitStatus=255

[Install]
WantedBy=default.target
```

### catalog-data-sync.service

```ini
[Unit]
Description=Rebuild e2m2e catalog release and restart the data service
After=network-online.target
Wants=network-online.target

[Service]
Type=oneshot
WorkingDirectory=%h/services/e2m2e-catalog/src
ExecStart=%h/services/e2m2e-catalog/src/.venv/bin/python -m e2m2e.api.catalog_release --source %h/services/e2m2e-catalog/src/datasets/catalog_baseline --root %h/services/e2m2e-catalog/data --keep 5
ExecStartPost=/usr/bin/systemctl --user restart catalog-data.service

[Install]
WantedBy=default.target
```

## nginx vhost

证书还不存在时，完整 vhost 无法通过 `nginx -t`。首次部署先只写下面 80 端口的 server 块与 ACME location，执行 `sudo nginx -t && sudo systemctl reload nginx`，签发证书后，再补 443 的 server 块并再次 reload。

写入 jump 的 `/etc/nginx/sites-enabled/data.cislunarspace.cn`：

```nginx
# data.cislunarspace.cn 只读轨道数据服务
server {
    listen 80;
    listen [::]:80;
    server_name data.cislunarspace.cn;

    location /.well-known/acme-challenge/ {
        root /var/www/html;
        try_files $uri =404;
    }

    location / {
        return 301 https://$host$request_uri;
    }
}

server {
    listen 443 ssl http2;
    listen [::]:443 ssl http2;
    server_name data.cislunarspace.cn;

    ssl_certificate     /home/ubuntu/acme-data/fullchain.pem;
    ssl_certificate_key /home/ubuntu/acme-data/key.pem;
    ssl_protocols TLSv1.2 TLSv1.3;
    ssl_session_cache shared:SSL_DATA:10m;
    ssl_session_timeout 1d;
    ssl_session_tickets off;
    server_tokens off;

    add_header Strict-Transport-Security "max-age=31536000; includeSubDomains" always;
    add_header X-Content-Type-Options "nosniff" always;
    add_header X-Frame-Options "SAMEORIGIN" always;
    add_header Referrer-Policy "strict-origin-when-cross-origin" always;

    client_max_body_size 1m;

    location / {
        limit_except GET HEAD {
            deny all;
        }

        proxy_pass http://127.0.0.1:17864;
        proxy_http_version 1.1;
        proxy_set_header Host $host;
        proxy_set_header X-Real-IP $remote_addr;
        proxy_set_header X-Forwarded-For $proxy_add_x_forwarded_for;
        proxy_set_header X-Forwarded-Proto $scheme;
        proxy_read_timeout 60s;
        proxy_send_timeout 60s;
    }

    access_log /var/log/nginx/data-access.log;
}
```

改完执行 `sudo nginx -t && sudo systemctl reload nginx`。nginx 对写方法返回 403，应用对写方法返回 405，两层语义不同但都拒绝写入。

## 证书

在 jump 上用已有的 acme.sh 账户签发，webroot 与现有域名一致：

```bash
sudo mkdir -p /home/ubuntu/acme-data
sudo /home/ubuntu/.acme.sh/acme.sh --issue \
    --home /home/ubuntu/.acme.sh \
    --server letsencrypt \
    -d data.cislunarspace.cn \
    --webroot /var/www/html \
    --keylength ec-256
sudo /home/ubuntu/.acme.sh/acme.sh --install-cert \
    --home /home/ubuntu/.acme.sh \
    -d data.cislunarspace.cn --ecc \
    --fullchain-file /home/ubuntu/acme-data/fullchain.pem \
    --key-file /home/ubuntu/acme-data/key.pem \
    --reloadcmd "sudo systemctl reload nginx"
```

`--home` 必须显式给。sudo 下默认 HOME 是 `/root`，漏掉它时证书会写进 `/root/.acme.sh`，而 jump 的续期定时器只扫描 `/home/ubuntu/.acme.sh`，证书到期不会续期。`--server letsencrypt` 与现有域名的 CA 一致，acme.sh 3.x 未指定时默认 ZeroSSL，已有账户不可复用。

证书续期由 `acme-sh-renew.timer` 负责。`--install-cert` 把续期后的文件写到同一路径并执行 reload。

## 同步与回滚

基线数据更新后：

```bash
git -C ~/services/e2m2e-catalog/src fetch origin
git -C ~/services/e2m2e-catalog/src checkout master
git -C ~/services/e2m2e-catalog/src pull --ff-only
make -C ~/services/e2m2e-catalog/src dev   # 代码有变化时才需要
systemctl --user start catalog-data-sync.service
```

同版本已发布时构建入口直接复用现有目录，不产生第二个版本。基线版本变化或来源提交变化会产生新版本目录并切换 `current`，随后重启服务进程。旧版本按 `--keep` 清理。

回滚：

```bash
cd ~/services/e2m2e-catalog/data
ln -sfn releases/<旧版本> .current.tmp && mv -Tf .current.tmp current
systemctl --user restart catalog-data.service
```

`current` 是相对软链，切换后立即生效。服务启动时读取清单与索引，因此切换版本必须重启进程。

## 访问控制与凭证

- 服务匿名只读，应用与 nginx 都只放行 GET 与 HEAD，没有写入、上传或删除端点。
- 仓库不保存任何密钥。隧道使用本机的 `~/.ssh/thinkstation.pem`，权限保持在 600。
- jump 上的证书与账户在 `/home/ubuntu/acme-data` 与 `/home/ubuntu/.acme.sh`，由 jump 的维护者管理。
- nginx 配置需要 jump 的 sudo 权限，改动前先 `nginx -t`。

## 排错

按请求经过的组件从内到外检查：

```bash
# 本机服务
curl -sS http://127.0.0.1:18090/healthz
systemctl --user status catalog-data.service
journalctl --user -u catalog-data.service -n 50 --no-pager

# 隧道
curl -sS http://127.0.0.1:17864/healthz   # 在 jump 上执行
systemctl --user status catalog-data-tunnel.service
journalctl --user -u catalog-data-tunnel.service -n 50 --no-pager

# nginx 与证书
sudo nginx -t
curl -sS https://data.cislunarspace.cn/healthz
openssl s_client -connect data.cislunarspace.cn:443 -servername data.cislunarspace.cn </dev/null 2>/dev/null | openssl x509 -noout -subject -dates

# DNS
dig +short data.cislunarspace.cn
```

常见问题：

- 本机健康检查失败：看服务日志里的数据集路径与清单错误，确认 `data/current` 指向存在且完整的版本目录。
- 本机正常而 jump 的 17864 不通：隧道单元未启用或端口被占用，先查 `ss -ltn`，再重启隧道单元。
- jump 正常而 HTTPS 失败：证书路径、vhost 的 `server_name` 或 `nginx -t` 报错。
- 版本切换后仍是旧数据：服务启动时加载清单，切换 `current` 后要重启 `catalog-data.service`。
